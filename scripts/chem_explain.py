#!/usr/bin/env python3
"""
Explain a Chemical Name (or the Preferred IUPAC Name of a Structure)

Collects facts from tools only: OPSIN parsing, RDKit structure and CIP
labels, and Orthonym's name and name tree. Nothing is inferred from the
text of the name. A language model can write the explanation from this
output; this script never fabricates a breakdown. When Orthonym does not
decompose a name (for example ring parents such as aspirin or caffeine),
the output says so.

Usage:
    python chem_explain.py "(4E)-3-chlorohex-4-en-1-ol"
    python chem_explain.py "2-acetoxybenzoic acid"
    python chem_explain.py "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O" --json
    python chem_explain.py glycerol --image glycerol.png

From Python in another directory:
    import sys; sys.path.insert(0, "<skill>/scripts")
    from chem_explain import explain

Exit status: 0 on success (including "the given name is not the PIN"),
1 if the input cannot be resolved or Orthonym abstains, 2 for setup errors.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import (  # noqa: E402
    Chem,
    detect_input_type,
    name_to_smiles_with_source,
    opsin_to_smiles,
)
from chem_name import (  # noqa: E402
    SetupError,
    _count_undefined_stereo,
    _expand_input,
    _get_namer,
    _inchikey,
)


def _normalize(name: str) -> str:
    """Normalize a name for comparison: case and whitespace only."""
    return "".join(name.lower().split())


def _mol_from_smiles(smiles: str | None) -> Chem.Mol | None:
    return Chem.MolFromSmiles(smiles) if smiles else None


def _key_of_smiles(smiles: str | None) -> str | None:
    mol = _mol_from_smiles(smiles)
    return _inchikey(mol) if mol is not None else None


def structure_facts(mol: Chem.Mol) -> dict:
    """
    Compute structure facts with RDKit.

    Atom indices in the result refer to the atom order of the returned
    canonical SMILES (the molecule is re-parsed from it), which is also the
    order used by draw_structure().

    Args:
        mol: RDKit molecule (stereo perceived)

    Returns:
        Dict with smiles, inchikey, formula, heavy_atoms, rings, stereo
        (defined stereocenters and E/Z bonds with CIP labels), and
        undefined_stereo (count of unspecified stereo elements)
    """
    from rdkit.Chem import rdCIPLabeler, rdMolDescriptors

    smiles = Chem.MolToSmiles(mol)
    reparsed = Chem.MolFromSmiles(smiles)
    if reparsed is not None:
        mol = reparsed
    work = Chem.Mol(mol)
    stereo = []
    try:
        rdCIPLabeler.AssignCIPLabels(work)
    except Exception:
        pass
    for atom in work.GetAtoms():
        if atom.HasProp("_CIPCode"):
            stereo.append({
                "type": "center", "atom_index": atom.GetIdx(),
                "element": atom.GetSymbol(),
                "cip": atom.GetProp("_CIPCode"),
            })
    for bond in work.GetBonds():
        if bond.HasProp("_CIPCode"):
            stereo.append({
                "type": "double_bond",
                "atoms": [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()],
                "elements": [bond.GetBeginAtom().GetSymbol(),
                             bond.GetEndAtom().GetSymbol()],
                "cip": bond.GetProp("_CIPCode"),
            })
    return {
        "smiles": smiles,
        "inchikey": _inchikey(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "stereo": stereo,
        "undefined_stereo": _count_undefined_stereo(mol),
    }


def _node_to_dict(node) -> dict:
    """Serialize an Orthonym NameTreeNode (recursively) to plain dicts."""
    unsat = getattr(node, "unsaturation_locants", ((), ()))
    return {
        "parent_stem": node.parent_stem,
        "locants": list(node.locants or ()),
        "suffix": node.suffix,
        "prefixes": [_node_to_dict(p) for p in (node.prefixes or ())],
        "stereo": node.stereo,
        "indicated_h": list(node.indicated_h or ()),
        "unsaturation_locants": {
            "double": list(unsat[0]) if len(unsat) > 0 else [],
            "triple": list(unsat[1]) if len(unsat) > 1 else [],
        },
        "class_id": node.class_id,
        "multiplicative_prefix": node.multiplicative_prefix,
        "parenthesization_hint": bool(node.parenthesization_hint),
        "iupac_section_cite": node.iupac_section_cite,
    }


def _tree_info(tree) -> dict | None:
    """Serialize a name tree and flag whether it was decomposed."""
    if tree is None:
        return None
    data = _node_to_dict(tree)
    data["decomposed"] = bool(data["suffix"] or data["prefixes"])
    return data


def explain(
    chemical: str,
    input_type: str = "auto",
    emit_tier: str | None = None,
    style: str = "pin",
    xyz_charge: int = 0,
    allow_network: bool = True
) -> dict:
    """
    Gather the facts needed to explain a name or a structure's PIN.

    Args:
        chemical: Name, SMILES, InChI, or structure file path
        input_type: 'auto', 'name', 'smiles', 'inchi', or 'file'
        emit_tier: Orthonym tier, or None for the default of the style
        style: Orthonym naming style ('pin', 'general', 'cas')
        xyz_charge: Total charge for .xyz files
        allow_network: If False, name resolution never queries PubChem

    Returns:
        Dict of facts (see the keys below); 'error' is set if the input
        could not be resolved. Keys: input, input_type, given_name,
        opsin_parsed, resolved_by, trivial_name, structure, pin, tier,
        is_pin, opsin, source, reason, tree, atom_to_locant_hint,
        matches_pin, same_structure, pin_roundtrip_ok, name_with_tree_name,
        error.

    Raises:
        SetupError: If Orthonym is not installed or cannot start
        ValueError: If an input file cannot be read
    """
    from rdkit import RDLogger, rdBase

    RDLogger.DisableLog("rdApp.*")
    kind = detect_input_type(chemical) if input_type == "auto" else input_type
    out = {
        "input": chemical, "input_type": kind, "given_name": None,
        "opsin_parsed": None, "resolved_by": None, "trivial_name": False,
        "structure": None, "pin": None, "tier": None, "is_pin": False,
        "opsin": None, "source": None, "reason": None, "tree": None,
        "atom_to_locant_hint": None, "matches_pin": None,
        "same_structure": None, "pin_roundtrip_ok": None,
        "name_with_tree_name": None, "error": None,
    }

    mol = None
    given_key = None
    if kind == "name":
        out["given_name"] = chemical
        smiles = opsin_to_smiles(chemical)
        out["opsin_parsed"] = smiles is not None
        if smiles:
            out["resolved_by"] = "opsin"
        else:
            if allow_network:
                smiles, source = name_to_smiles_with_source(chemical)
            else:
                import common
                saved = common.HAS_PUBCHEM
                common.HAS_PUBCHEM = False
                try:
                    smiles, source = name_to_smiles_with_source(chemical)
                finally:
                    common.HAS_PUBCHEM = saved
            out["resolved_by"] = source
            out["trivial_name"] = bool(smiles)
        mol = _mol_from_smiles(smiles)
        if mol is None:
            out["error"] = f"could not resolve chemical name '{chemical}'"
            return out
        given_key = _inchikey(mol)
    else:
        records = _expand_input(chemical, kind, xyz_charge)
        label, mol, error = records[0]
        if len(records) > 1:
            print(f"note: {chemical} has {len(records)} records; explaining "
                  f"the first ({label})", file=sys.stderr)
        if mol is None:
            out["error"] = error
            return out

    out["structure"] = structure_facts(mol)
    namer = _get_namer(emit_tier, style)
    with rdBase.BlockLogs():
        result = namer.name_tiered(mol)
        try:
            tree_result = namer.name_with_tree(mol)
        except Exception as e:
            tree_result = None
            print(f"note: name tree unavailable: {e}", file=sys.stderr)

    out["tier"] = result.get("tier")
    out["is_pin"] = bool(result.get("is_pin"))
    out["opsin"] = result.get("opsin")
    out["source"] = result.get("source")
    if result.get("tier") == "abstain" or not result.get("name"):
        parts = [result.get("name"), result.get("limit_code")]
        out["reason"] = ": ".join(p for p in parts if p) or \
            "Orthonym abstained"
        out["error"] = f"Orthonym abstained: {out['reason']}"
    else:
        out["pin"] = result["name"]

    if tree_result is not None:
        out["name_with_tree_name"] = tree_result.name
        if out["pin"] is not None:
            # name_tiered is authoritative; the tree is only trusted if
            # it describes the same name
            if tree_result.name == out["pin"]:
                out["tree"] = _tree_info(tree_result.tree)
                hint = getattr(tree_result, "atom_to_locant_hint", None)
                out["atom_to_locant_hint"] = hint or None
            else:
                print("note: name_with_tree returned a different name than "
                      "name_tiered; the tree is omitted", file=sys.stderr)

    if kind == "name" and out["pin"]:
        out["matches_pin"] = \
            _normalize(chemical) == _normalize(out["pin"])
        out["same_structure"] = given_key == _inchikey(mol)
        back = opsin_to_smiles(out["pin"])
        out["pin_roundtrip_ok"] = \
            back is not None and _key_of_smiles(back) == given_key
    return out


def _format_locants(values: list) -> str:
    return ",".join(str(v) for v in values) if values else "none"


def _format_node(node: dict, indent: int, lines: list[str]) -> None:
    pad = "  " * indent
    lines.append(f"{pad}- stem: {node['parent_stem']}")
    details = [
        ("locants", node["locants"] or None),
        ("suffix", node["suffix"]),
        ("multiplicative prefix", node["multiplicative_prefix"]),
        ("stereo", node["stereo"]),
        ("indicated hydrogen", node["indicated_h"] or None),
        ("double bond locants", node["unsaturation_locants"]["double"] or None),
        ("triple bond locants", node["unsaturation_locants"]["triple"] or None),
        ("class", node["class_id"] or None),
        ("Blue Book sections", node["iupac_section_cite"]),
    ]
    for label, value in details:
        if value:
            shown = _format_locants(value) if isinstance(value, list) \
                else value
            lines.append(f"{pad}    {label}: {shown}")
    for child in node["prefixes"]:
        lines.append(f"{pad}    prefix:")
        _format_node(child, indent + 2, lines)


def format_text(data: dict) -> str:
    """Format explain() output as labeled plain text."""
    lines = ["== Input =="]
    lines.append(f"input: {data['input']} (type: {data['input_type']})")
    if data["given_name"] is not None:
        lines.append(f"parsed by OPSIN: {'yes' if data['opsin_parsed'] else 'no'}")
        if data["resolved_by"]:
            lines.append(f"resolved by: {data['resolved_by']}")
        if data["trivial_name"]:
            lines.append("note: OPSIN cannot parse this as systematic "
                         "nomenclature; it is a common/trivial name "
                         f"resolved from {data['resolved_by']}")
    if data["structure"] is None:
        lines.append(f"error: {data['error']}")
        return "\n".join(lines)

    st = data["structure"]
    lines += ["", "== Structure (RDKit) ==",
              f"canonical SMILES: {st['smiles']}",
              f"InChIKey: {st['inchikey']}",
              f"formula: {st['formula']}",
              f"heavy atoms: {st['heavy_atoms']}",
              f"rings: {st['rings']}"]

    lines += ["", "== Preferred IUPAC name (Orthonym) =="]
    if data["pin"]:
        lines.append(f"name: {data['pin']}")
        lines.append(f"tier: {data['tier']} (is_pin: {data['is_pin']}, "
                     f"OPSIN check: {data['opsin']}, source: {data['source']})")
        if data["tier"] != "pin_verified":
            lines.append("note: not a verified Preferred IUPAC Name")
    else:
        lines.append(f"no name: {data['reason']}")

    if data["matches_pin"] is not None:
        lines += ["", "== Comparison ==",
                  f"given name: {data['given_name']}",
                  f"Orthonym name: {data['pin']}",
                  f"given name matches Orthonym name "
                  f"(case/whitespace only): {data['matches_pin']}",
                  f"same structure as Orthonym named: {data['same_structure']}",
                  f"Orthonym name parsed back by OPSIN to the same "
                  f"structure: {data['pin_roundtrip_ok']}"]

    if data["pin"]:
        lines += ["", "== Name parts (Orthonym name tree) =="]
        tree = data["tree"]
        if tree is None:
            lines.append("tree not available")
        elif not tree["decomposed"]:
            lines.append("tree not decomposed for this name (Orthonym did "
                         "not break it into parts)")
            lines.append(f"class: {tree['class_id'] or 'n/a'}")
            if tree["iupac_section_cite"]:
                lines.append(
                    f"Blue Book sections: {tree['iupac_section_cite']}")
        else:
            _format_node(tree, 0, lines)
        if data["atom_to_locant_hint"]:
            lines.append(f"atom to locant: {data['atom_to_locant_hint']}")

    lines += ["", "== Stereo (atom indices follow the canonical SMILES) =="]
    if not st["stereo"]:
        lines.append("no defined stereocenters or stereo double bonds")
    for item in st["stereo"]:
        if item["type"] == "center":
            lines.append(f"stereocenter: atom {item['atom_index']} "
                         f"({item['element']}), CIP {item['cip']}")
        else:
            lines.append(f"double bond: atoms {item['atoms'][0]}-"
                         f"{item['atoms'][1]}, CIP {item['cip']}")
    if st["undefined_stereo"]:
        lines.append(f"undefined stereo elements: {st['undefined_stereo']} "
                     "(the name omits their descriptors)")
    if data["error"]:
        lines += ["", f"error: {data['error']}"]
    return "\n".join(lines)


def draw_structure(
    smiles: str,
    path: str,
    show_atom_indices: bool = False
) -> bool:
    """
    Draw the 2D structure with CIP stereo annotations.

    Args:
        smiles: Structure SMILES
        path: Output file (.png or .svg)
        show_atom_indices: Whether to show atom indices

    Returns:
        True if the image was written
    """
    from chem_2d import mol_to_image
    from rdkit.Chem import rdCIPLabeler

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    try:
        rdCIPLabeler.AssignCIPLabels(mol)
    except Exception:
        pass
    fmt = "svg" if Path(path).suffix.lower() == ".svg" else "png"
    return mol_to_image(mol, path, width=400, height=400, format=fmt,
                        show_atom_numbers=show_atom_indices,
                        stereo_annotation=True)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Explain a chemical name or the PIN of a structure "
                    "using only tool-produced facts",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s "(4E)-3-chlorohex-4-en-1-ol"
  %(prog)s "2-acetoxybenzoic acid"
  %(prog)s "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O" --json
  %(prog)s glycerol --image glycerol.png
"""
    )
    parser.add_argument("input", help="Name, SMILES, InChI, or structure file")
    parser.add_argument("--input-type", "-t",
                        choices=["auto", "name", "smiles", "inchi", "file"],
                        default="auto", help="Input type (default: auto)")
    parser.add_argument("--emit-tier", default=None,
                        choices=["pin", "valid", "complete", "best-effort",
                                 "full-coverage"],
                        help="Orthonym tier (default: per style)")
    parser.add_argument("--style", choices=["pin", "general", "cas"],
                        default="pin", help="Naming style (default: pin)")
    parser.add_argument("--json", action="store_true",
                        help="Output a single JSON object")
    parser.add_argument("--image", metavar="PATH",
                        help="Write a 2D depiction (.png or .svg) with CIP "
                             "stereo labels")
    parser.add_argument("--atom-indices", action="store_true",
                        help="Show atom indices in the image")
    parser.add_argument("--no-network", action="store_true",
                        help="Never query PubChem for names")
    parser.add_argument("--charge", type=int, default=0,
                        help="Total charge for .xyz files (default: 0)")
    args = parser.parse_args()

    try:
        data = explain(args.input, args.input_type, args.emit_tier,
                       args.style, xyz_charge=args.charge,
                       allow_network=not args.no_network)
    except SetupError as e:
        print(e, file=sys.stderr)
        sys.exit(2)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(2)

    if args.image and data["structure"]:
        if draw_structure(data["structure"]["smiles"], args.image,
                          args.atom_indices):
            print(f"Wrote image: {args.image}", file=sys.stderr)
        else:
            print(f"Error: could not write image {args.image}",
                  file=sys.stderr)

    print(json.dumps(data, indent=2) if args.json else format_text(data))
    sys.exit(1 if data["error"] else 0)


if __name__ == "__main__":
    main()
