#!/usr/bin/env python3
"""
Structure to IUPAC Name Converter

Generates verified IUPAC names from SMILES, InChI, common names, or
structure files (MOL/SDF/MOL2/PDB/XYZ/SMI/...) using the Orthonym package.

Orthonym never guesses: when it cannot produce a name it abstains, and this
script reports the reason instead of inventing a name.

Usage:
    python chem_name.py "CCO"
    python chem_name.py caffeine -t name
    python chem_name.py molecules.sdf --json
    python chem_name.py "CS(C)=O" --style general

From Python in another directory:
    import sys; sys.path.insert(0, "<skill>/scripts")
    from chem_name import iupac_name

Exit status: 0 if every record was named, 1 if any record could not be
named or parsed, 2 for setup errors (Orthonym missing, unreadable file).

Citation: Rajan, K.; Zielesny, A.; Steinbeck, C. Orthonym: verified IUPAC
names for chemical structures in the wild. ChemRxiv 2026.
doi:10.26434/chemrxiv.15009769/v1
"""

import argparse
import contextlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import (  # noqa: E402
    Chem,
    detect_input_type,
    name_to_smiles,
    read_structure_file,
)

EMIT_TIERS = ["pin", "valid", "complete", "best-effort", "full-coverage"]
STYLES = ["pin", "general", "cas"]

INSTALL_HELP = """\
Error: Orthonym is required for IUPAC naming and is not installed.
Install it with:
    pip install orthonym --break-system-packages
    orthonym --fetch-jars
Orthonym needs Java 11+ and downloads two jar files (~17 MB, OPSIN and
centres) from github.com on first use. Note that it pins rdkit==2026.3.5,
so installing it may change your RDKit version (a virtual environment is
recommended)."""


class SetupError(RuntimeError):
    """Raised when naming cannot run (Orthonym, Java, or jars missing)."""


_NAMERS: dict = {}


def _get_namer(emit_tier: str | None, style: str):
    """
    Build (or reuse) one shared Orthonym instance for a tier and style.

    Orthonym is imported lazily because it is optional. The tier flags are
    applied explicitly because a bare Orthonym() runs the strict PIN-only
    tier, unlike name_compound()'s default tier for the style.

    Args:
        emit_tier: Tier name, or None for Orthonym's default for the style
        style: 'pin', 'general', or 'cas'

    Returns:
        An Orthonym instance

    Raises:
        SetupError: If Orthonym or its Java runtime cannot be set up
    """
    key = (emit_tier, style)
    if key in _NAMERS:
        return _NAMERS[key]
    try:
        from rdkit import rdBase

        with rdBase.BlockLogs():  # importing Orthonym logs to RDKit
            from orthonym import Orthonym
            from orthonym.jars import JarUnavailable, require_all
            from orthonym.tiers import default_tier, emit_tier_flags
    except ImportError:
        raise SetupError(INSTALL_HELP)
    # Resolve (and on first use download) the jars BEFORE choosing the
    # default tier: default_tier() only returns "best-effort" when the OPSIN
    # jar is already present. This mirrors orthonym's own CLI startup, and
    # honors ORTHONYM_NO_DOWNLOAD and ORTHONYM_ALLOW_REDUCED.
    try:
        with rdBase.BlockLogs():
            require_all()
    except JarUnavailable as e:
        raise SetupError(
            f"Error: Orthonym jars are not available ({e}). Run "
            "`orthonym --fetch-jars` (needs network access to github.com) "
            "or set ORTHONYM_JAR_DIR; ORTHONYM_ALLOW_REDUCED=1 allows "
            "unverified PIN-tier naming without the jars."
        )
    tier = emit_tier or default_tier(style)
    try:
        with rdBase.BlockLogs():
            namer = Orthonym(style=style, **emit_tier_flags(tier))
    except Exception as e:
        raise SetupError(
            f"Error: could not start Orthonym ({e}). It needs Java 11+ and "
            "the OPSIN/centres jars; run `orthonym --fetch-jars` (needs "
            "network access to github.com) or set ORTHONYM_JAR_DIR."
        )
    _NAMERS[key] = namer
    return namer


def _count_undefined_stereo(mol: Chem.Mol) -> int:
    """Count stereocenters and stereo double bonds with no configuration."""
    try:
        infos = Chem.FindPotentialStereo(mol)
    except Exception:
        return 0
    return sum(1 for info in infos
               if info.specified == Chem.StereoSpecified.Unspecified)


def _inchikey(mol: Chem.Mol) -> str | None:
    try:
        key = Chem.MolToInchiKey(mol)
        return key or None
    except Exception:
        return None


def _expand_input(
    text: str,
    input_type: str,
    xyz_charge: int
) -> list[tuple[str, Chem.Mol | None, str | None]]:
    """
    Expand one user input into (label, mol, error) records.

    Raises:
        ValueError: If a file cannot be read at all
    """
    kind = detect_input_type(text) if input_type == "auto" else input_type
    if kind == "file":
        records = read_structure_file(text, xyz_charge=xyz_charge)
        if not records:
            return [(text, None, f"no readable molecules in {text}")]
        return [(label, mol, None) for label, mol in records]

    smiles = text
    if kind == "name":
        # name_to_smiles prints diagnostics on stdout; keep stdout clean
        with contextlib.redirect_stdout(sys.stderr):
            smiles = name_to_smiles(text)
        if not smiles:
            return [(text, None, f"could not resolve chemical name '{text}'")]
    if kind == "inchi":
        mol = Chem.MolFromInchi(text)
    else:
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return [(text, None, f"could not parse {kind}: {text}")]
    return [(text, mol, None)]


def name_records(
    inputs: list[str],
    input_type: str = "auto",
    emit_tier: str | None = None,
    style: str = "pin",
    xyz_charge: int = 0
) -> list[dict]:
    """
    Name every molecule in a list of inputs.

    Each input is a SMILES, InChI, chemical name, or structure file path;
    files may contribute many records. One Orthonym instance is shared.

    Args:
        inputs: Identifiers or file paths
        input_type: 'auto', 'smiles', 'inchi', 'name', or 'file'
        emit_tier: Orthonym tier ('pin', 'valid', 'complete', 'best-effort',
            'full-coverage') or None for the default of the style
        style: Naming style ('pin', 'general', 'cas')
        xyz_charge: Total charge used to perceive bonds in .xyz files

    Returns:
        List of dicts with keys input, label, smiles, inchikey, name, tier,
        is_pin, opsin, source, undefined_stereo, reason. name is None and
        reason is set when no name could be produced.

    Raises:
        SetupError: If Orthonym is not installed or cannot start
        ValueError: If an input file is missing or has an unsupported format
    """
    from rdkit import RDLogger, rdBase

    RDLogger.DisableLog("rdApp.*")
    rows = []
    for text in inputs:
        for label, mol, error in _expand_input(text, input_type, xyz_charge):
            row = {
                "input": text, "label": label, "smiles": None,
                "inchikey": None, "name": None, "tier": None,
                "is_pin": False, "opsin": None, "source": None,
                "undefined_stereo": 0, "reason": error,
            }
            if mol is not None:
                row["smiles"] = Chem.MolToSmiles(mol)
                row["inchikey"] = _inchikey(mol)
                row["undefined_stereo"] = _count_undefined_stereo(mol)
                namer = _get_namer(emit_tier, style)
                # Orthonym toggles RDKit log streams itself; block them all
                with rdBase.BlockLogs():
                    result = namer.name_tiered(mol)
                row["tier"] = result.get("tier")
                row["is_pin"] = bool(result.get("is_pin"))
                row["opsin"] = result.get("opsin")
                row["source"] = result.get("source")
                if result.get("tier") != "abstain" and result.get("name"):
                    row["name"] = result["name"]
                else:
                    parts = [result.get("name"), result.get("limit_code")]
                    row["reason"] = ": ".join(p for p in parts if p) \
                        or "Orthonym abstained"
            rows.append(row)
    return rows


def iupac_name(
    chemical: str,
    input_type: str = "auto",
    emit_tier: str | None = None,
    style: str = "pin"
) -> str | None:
    """
    Get the IUPAC name of one chemical (the first record for files).

    Args:
        chemical: SMILES, InChI, chemical name, or structure file path
        input_type: 'auto', 'smiles', 'inchi', 'name', or 'file'
        emit_tier: Orthonym tier, or None for the default of the style
        style: Naming style ('pin', 'general', 'cas')

    Returns:
        The name, or None if the input could not be parsed or Orthonym
        abstained
    """
    rows = name_records([chemical], input_type, emit_tier, style)
    return rows[0]["name"] if rows else None


def _format_text(rows: list[dict]) -> str:
    """Format rows as plain text and emit notes on stderr."""
    multi = len(rows) > 1
    lines = []
    for row in rows:
        label = row["label"]
        if row["name"] is None:
            print(f"no name for {label}: {row['reason']}", file=sys.stderr)
            if multi:
                lines.append(f"{label}\t")
            continue
        if row["tier"] != "pin_verified":
            print(f"note: {label}: {row['tier']} "
                  "(not a verified Preferred IUPAC Name)", file=sys.stderr)
        n = row["undefined_stereo"]
        if n:
            print(f"note: {label}: {n} stereocenter(s)/stereo bond(s) are "
                  "undefined, so the name omits those descriptors",
                  file=sys.stderr)
        lines.append(f"{label}\t{row['name']}" if multi else row["name"])
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate verified IUPAC names with Orthonym",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s "CCO"
  %(prog)s caffeine -t name
  %(prog)s "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
  %(prog)s molecules.sdf --json -o names.json
  %(prog)s "CS(C)=O" --style general
"""
    )
    parser.add_argument("inputs", nargs="+", metavar="INPUT",
                        help="SMILES, InChI, name, or structure file")
    parser.add_argument("--input-type", "-t",
                        choices=["auto", "smiles", "inchi", "name", "file"],
                        default="auto",
                        help="Input type (default: auto)")
    parser.add_argument("--emit-tier", choices=EMIT_TIERS, default=None,
                        help="Orthonym tier (default: per style)")
    parser.add_argument("--style", choices=STYLES, default="pin",
                        help="Naming style (default: pin)")
    parser.add_argument("--json", action="store_true",
                        help="Output a JSON list of records")
    parser.add_argument("--output", "-o", help="Write output to a file")
    parser.add_argument("--charge", type=int, default=0,
                        help="Total charge for bond perception in .xyz "
                             "files (default: 0)")
    args = parser.parse_args()

    try:
        rows = name_records(args.inputs, args.input_type, args.emit_tier,
                            args.style, xyz_charge=args.charge)
    except SetupError as e:
        print(e, file=sys.stderr)
        sys.exit(2)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(2)

    if args.json:
        for row in rows:
            if row["name"] is None:
                print(f"no name for {row['label']}: {row['reason']}",
                      file=sys.stderr)
        output = json.dumps(rows, indent=2)
    else:
        output = _format_text(rows)

    if args.output:
        Path(args.output).write_text(output + "\n" if output else "")
    elif output:
        print(output)

    sys.exit(0 if rows and all(r["name"] for r in rows) else 1)


if __name__ == "__main__":
    main()
