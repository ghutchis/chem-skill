#!/usr/bin/env python3
"""
Common utilities for chemical visualization.

Shared functions for name resolution, SMILES parsing, and molecule handling.
"""

import sys
from pathlib import Path

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    print("Error: RDKit is required. Install with: pip install rdkit --break-system-packages")
    sys.exit(1)

# Try to import local common_molecules dictionary
try:
    # Check if common_molecules.py is in the same directory as this script
    script_dir = Path(__file__).parent
    if (script_dir / "common_molecules.py").exists():
        sys.path.insert(0, str(script_dir))
    from common_molecules import get_smiles as get_common_smiles
    HAS_COMMON_MOLECULES = True
except ImportError:
    get_common_smiles = None
    HAS_COMMON_MOLECULES = False

try:
    import py2opsin
    HAS_OPSIN = True
except ImportError:
    py2opsin = None
    HAS_OPSIN = False

try:
    import pubchempy as pcp
    HAS_PUBCHEM = True
except ImportError:
    pcp = None
    HAS_PUBCHEM = False


def opsin_to_smiles(chemical_name: str) -> str | None:
    """
    Parse a chemical name with OPSIN only (offline, no dictionary or network).

    Args:
        chemical_name: IUPAC or common name

    Returns:
        SMILES string, or None if py2opsin is missing or OPSIN cannot parse
        the name
    """
    if not HAS_OPSIN:
        return None
    try:
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            smiles = py2opsin.py2opsin(chemical_name)
        if smiles and isinstance(smiles, str) and smiles.strip():
            return smiles.strip()
    except Exception:
        pass
    return None


def name_to_smiles_with_source(
    chemical_name: str
) -> tuple[str | None, str | None]:
    """
    Convert a chemical name to SMILES and report which resolver succeeded.

    Resolution order is the same as name_to_smiles: local common_molecules
    dictionary, OPSIN, then PubChem (network).

    Args:
        chemical_name: Common name or IUPAC name of the chemical

    Returns:
        Tuple of (SMILES or None, source), where source is
        'common_molecules', 'opsin', 'pubchem', or None if not found
    """
    # 1. Local dictionary (fastest, no network)
    if HAS_COMMON_MOLECULES:
        try:
            smiles = get_common_smiles(chemical_name)
            if smiles:
                return smiles, "common_molecules"
        except Exception:
            pass  # Fall through to other methods

    # 2. OPSIN is local (no network required)
    smiles = opsin_to_smiles(chemical_name)
    if smiles:
        return smiles, "opsin"

    # 3. PubChem (requires network)
    if HAS_PUBCHEM:
        try:
            compounds = pcp.get_compounds(chemical_name, 'name')
            if compounds:
                # Use .smiles property (isomeric SMILES with stereochemistry)
                smiles = compounds[0].smiles
                if smiles:
                    return smiles, "pubchem"
        except Exception as e:
            print(f"PubChem lookup failed: {e}")
            return None, None

    # No methods available or all failed
    if not HAS_COMMON_MOLECULES and not HAS_PUBCHEM and not HAS_OPSIN:
        print("Warning: No chemical name resolution available.")
        print("Options:")
        print("  - Place common_molecules.py in the scripts directory")
        print("  - Install pubchempy: pip install pubchempy --break-system-packages")
        print("  - Install py2opsin: pip install py2opsin --break-system-packages")

    return None, None


def name_to_smiles(chemical_name: str) -> str | None:
    """
    Convert a chemical name to SMILES.
    
    Resolution order (prioritizing offline sources):
    1. Local common_molecules dictionary (no network, instant)
    2. py2opsin / OPSIN (no network, local IUPAC parser)
    3. PubChem (requires network)
    
    Args:
        chemical_name: Common name or IUPAC name of the chemical
        
    Returns:
        SMILES string or None if not found
    """
    return name_to_smiles_with_source(chemical_name)[0]


def smiles_to_mol(smiles: str) -> Chem.Mol | None:
    """
    Convert SMILES string to RDKit Mol object.
    
    Args:
        smiles: SMILES string
        
    Returns:
        RDKit Mol object or None if parsing fails
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        print(f"Error: Could not parse SMILES: {smiles}")
        return None
    return mol


def inchi_to_mol(inchi: str) -> Chem.Mol | None:
    """
    Convert InChI string to RDKit Mol object.
    
    Args:
        inchi: InChI string
        
    Returns:
        RDKit Mol object or None if parsing fails
    """
    mol = Chem.MolFromInchi(inchi)
    if mol is None:
        print(f"Error: Could not parse InChI: {inchi}")
        return None
    return mol


SUPPORTED_FILE_FORMATS = (
    ".mol, .sdf, .sd, .mol2, .pdb, .xyz, .smi, .smiles, .txt, .inchi "
    "(other formats are read through Open Babel if it is installed)"
)


def _is_smiles(text: str) -> bool:
    """Return True if RDKit can parse text as SMILES (logging suppressed)."""
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    try:
        return bool(text.strip()) and Chem.MolFromSmiles(text) is not None
    finally:
        RDLogger.EnableLog("rdApp.*")


def detect_input_type(text: str) -> str:
    """
    Guess what kind of chemical identifier a string is.

    Checks, in order: an existing file path ("file"), an "InChI=" prefix
    ("inchi"), a string RDKit can parse as SMILES ("smiles"), otherwise
    "name". The guess is ambiguous for short strings that are both valid
    SMILES and names: "CO" is read as SMILES (methanol), not carbon
    monoxide, and a word such as "cc" or "N" is also valid SMILES. Pass an
    explicit input type when this matters.

    Args:
        text: File path, InChI, SMILES, or chemical name

    Returns:
        One of 'file', 'inchi', 'smiles', 'name'
    """
    try:
        if Path(text).is_file():
            return "file"
    except (OSError, ValueError):
        pass
    if text.startswith("InChI="):
        return "inchi"
    if _is_smiles(text):
        return "smiles"
    return "name"


def _read_text_lines(path: Path) -> list[str]:
    with open(path, encoding="utf-8", errors="replace") as handle:
        return handle.read().splitlines()


def _read_smiles_file(path: Path) -> list[tuple[str, Chem.Mol]]:
    records = []
    for lineno, line in enumerate(_read_text_lines(path), start=1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        mol = Chem.MolFromSmiles(parts[0])
        if mol is None:
            print(f"Warning: {path.name} line {lineno}: could not parse "
                  f"SMILES {parts[0]!r}; skipped", file=sys.stderr)
            continue
        label = parts[1].strip() if len(parts) > 1 else \
            f"{path.name}#{len(records) + 1}"
        records.append((label, mol))
    return records


def _read_inchi_file(path: Path) -> list[tuple[str, Chem.Mol]]:
    records = []
    for lineno, line in enumerate(_read_text_lines(path), start=1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        mol = Chem.MolFromInchi(line.split()[0])
        if mol is None:
            print(f"Warning: {path.name} line {lineno}: could not parse "
                  "InChI; skipped", file=sys.stderr)
            continue
        records.append((f"{path.name}#{len(records) + 1}", mol))
    return records


def _read_sdf_file(path: Path) -> list[tuple[str, Chem.Mol]]:
    records = []
    supplier = Chem.SDMolSupplier(str(path))
    for index, mol in enumerate(supplier, start=1):
        if mol is None:
            print(f"Warning: {path.name} record {index}: could not be "
                  "read; skipped", file=sys.stderr)
            continue
        title = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        records.append((title or f"{path.name}#{index}", mol))
    return records


def _read_xyz_file(path: Path, charge: int) -> list[tuple[str, Chem.Mol]]:
    from rdkit.Chem import rdDetermineBonds

    mol = Chem.MolFromXYZFile(str(path))
    if mol is None:
        print(f"Warning: could not read XYZ file {path.name}",
              file=sys.stderr)
        return []
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=charge)
    except Exception as e:
        print(f"Warning: could not perceive bonds in {path.name} for "
              f"total charge {charge}: {e}", file=sys.stderr)
        return []
    try:
        # Assign any stereochemistry that the geometry defines
        Chem.AssignStereochemistryFrom3D(mol)
    except Exception:
        pass
    print(f"Note: bonds and bond orders in {path.name} were perceived from "
          f"coordinates assuming total charge {charge}.", file=sys.stderr)
    return [(f"{path.name}#1", mol)]


def _read_openbabel_file(path: Path, ext: str) -> list[tuple[str, Chem.Mol]]:
    try:
        from openbabel import pybel
    except ImportError:
        raise ValueError(
            f"Unsupported file format '{ext}'. Supported formats: "
            f"{SUPPORTED_FILE_FORMATS}. Install Open Babel "
            "(e.g. pip install openbabel-wheel, or conda install openbabel) "
            "to read more formats."
        )
    records = []
    try:
        for index, m in enumerate(pybel.readfile(ext.lstrip("."), str(path)),
                                  start=1):
            smi = m.write("smi").split()
            mol = Chem.MolFromSmiles(smi[0]) if smi else None
            if mol is None:
                print(f"Warning: {path.name} record {index}: could not "
                      "convert from Open Babel; skipped", file=sys.stderr)
                continue
            records.append((m.title.strip() or f"{path.name}#{index}", mol))
    except (OSError, ValueError) as e:
        raise ValueError(f"Open Babel could not read {path.name}: {e}")
    return records


def read_structure_file(
    path: str,
    xyz_charge: int = 0
) -> list[tuple[str, Chem.Mol]]:
    """
    Read all molecules from a chemistry file.

    Format is chosen by extension (case-insensitive): .mol/.sdf/.sd,
    .mol2, .pdb, .xyz, .smi/.smiles/.txt (one SMILES per line, optional
    title), .inchi (one InChI per line). Other extensions are read with
    Open Babel's Python bindings when available. Unreadable records are
    skipped with a warning on stderr. Stereochemistry is assigned from
    3D coordinates or wedges by RDKit's defaults. For .xyz files, bonds
    are perceived from geometry assuming the given total charge.

    Args:
        path: Path to the structure file
        xyz_charge: Total molecular charge, used only for .xyz files

    Returns:
        List of (label, Mol) tuples. The label is the record title if it
        has one, else "<filename>#<n>".

    Raises:
        ValueError: If the format is unsupported or the file is unreadable
    """
    file_path = Path(path)
    if not file_path.is_file():
        raise ValueError(f"File not found: {path}")
    ext = file_path.suffix.lower()

    if ext in (".mol", ".sdf", ".sd"):
        return _read_sdf_file(file_path)
    if ext == ".mol2":
        mol = Chem.MolFromMol2File(str(file_path))
        if mol is None:
            return []
        title = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        return [(title or f"{file_path.name}#1", mol)]
    if ext == ".pdb":
        mol = Chem.MolFromPDBFile(str(file_path))
        if mol is None:
            return []
        return [(f"{file_path.name}#1", mol)]
    if ext in (".smi", ".smiles", ".txt"):
        return _read_smiles_file(file_path)
    if ext == ".xyz":
        return _read_xyz_file(file_path, xyz_charge)
    if ext == ".inchi":
        return _read_inchi_file(file_path)
    return _read_openbabel_file(file_path, ext)


def _first_record_mol(path: str) -> Chem.Mol | None:
    """Read a structure file and return its first molecule, or None."""
    try:
        records = read_structure_file(path)
    except ValueError as e:
        print(f"Error: {e}")
        return None
    if not records:
        print(f"Error: no readable molecules in {path}")
        return None
    if len(records) > 1:
        print(f"Note: {path} has {len(records)} records; using the first "
              f"({records[0][0]})", file=sys.stderr)
    return records[0][1]


def resolve_chemical(
    chemical: str,
    input_type: str = "name"
) -> tuple[Chem.Mol | None, str]:
    """
    Resolve a chemical identifier to an RDKit Mol object.
    
    Args:
        chemical: Chemical identifier (name, SMILES, InChI, or file path)
        input_type: Type of input ('name', 'smiles', 'inchi', 'file',
            'auto'). 'auto' uses detect_input_type(); 'file' reads the
            first record of a structure file.
        
    Returns:
        Tuple of (Mol object or None, title string)
    """
    if input_type == "auto":
        input_type = detect_input_type(chemical)

    title = chemical.title() if input_type == "name" else "Molecule"
    
    if input_type == "file":
        return _first_record_mol(chemical), title

    if input_type == "name":
        smiles = name_to_smiles(chemical)
        if smiles is None:
            print(f"Could not find chemical: {chemical}")
            print("Try using SMILES directly with --input-type smiles")
            return None, title
        mol = smiles_to_mol(smiles)
        
    elif input_type == "smiles":
        mol = smiles_to_mol(chemical)
        
    elif input_type == "inchi":
        mol = inchi_to_mol(chemical)
        
    else:
        print(f"Unknown input type: {input_type}")
        return None, title
    
    return mol, title


def get_smiles(chemical: str, input_type: str = "name") -> str | None:
    """
    Get SMILES string from a chemical identifier.
    
    Args:
        chemical: Chemical identifier (name, SMILES, InChI, or file path)
        input_type: Type of input ('name', 'smiles', 'inchi', 'file',
            'auto'); 'file' uses the first record of the file
        
    Returns:
        SMILES string or None
    """
    if input_type == "auto":
        input_type = detect_input_type(chemical)
    if input_type == "file":
        mol = _first_record_mol(chemical)
        return Chem.MolToSmiles(mol) if mol else None
    if input_type == "name":
        return name_to_smiles(chemical)
    elif input_type == "smiles":
        return chemical
    elif input_type == "inchi":
        mol = inchi_to_mol(chemical)
        if mol:
            return Chem.MolToSmiles(mol)
    return None


def get_available_methods() -> list[str]:
    """
    Get list of available name resolution methods.
    
    Returns:
        List of available method names
    """
    methods = []
    if HAS_COMMON_MOLECULES:
        methods.append("common_molecules (local dictionary)")
    if HAS_OPSIN:
        methods.append("py2opsin (local IUPAC parser)")
    if HAS_PUBCHEM:
        methods.append("pubchempy (network)")
    return methods


if __name__ == "__main__":
    # Test the module
    print("Chemical name resolution methods available:")
    for method in get_available_methods():
        print(f"  - {method}")
    print()
    
    # Test some lookups
    test_names = ["caffeine", "aspirin", "glucose", "benzene", "2-butanol"]
    print("Test lookups:")
    for name in test_names:
        smiles = name_to_smiles(name)
        if smiles:
            has_stereo = "@" in smiles
            stereo_note = " [stereo]" if has_stereo else ""
            print(f"  {name}: {smiles}{stereo_note}")
        else:
            print(f"  {name}: NOT FOUND")
