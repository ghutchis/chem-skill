"""Tests for structure-file reading, input detection, and IUPAC naming."""

import subprocess
import sys
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from common import detect_input_type, read_structure_file

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "chem_name.py"

try:
    import orthonym  # noqa: F401
    HAS_ORTHONYM = True
except ImportError:
    HAS_ORTHONYM = False

needs_orthonym = pytest.mark.skipif(
    not HAS_ORTHONYM, reason="orthonym is not installed")


# --- input detection -------------------------------------------------------

def test_detect_smiles():
    assert detect_input_type("CCO") == "smiles"
    assert detect_input_type("c1ccccc1") == "smiles"


def test_detect_ambiguous_is_smiles():
    # "CO" is methanol as SMILES, not carbon monoxide
    assert detect_input_type("CO") == "smiles"


def test_detect_inchi():
    assert detect_input_type("InChI=1S/CH4/h1H4") == "inchi"


def test_detect_name():
    assert detect_input_type("caffeine") == "name"
    assert detect_input_type("2-methylpropan-1-ol") == "name"


def test_detect_file(tmp_path):
    path = tmp_path / "x.smi"
    path.write_text("CCO\n")
    assert detect_input_type(str(path)) == "file"


# --- file reading ----------------------------------------------------------

def test_read_smi(tmp_path):
    path = tmp_path / "list.smi"
    path.write_text("# comment\n\nCCO ethanol\nc1ccccc1\n")
    records = read_structure_file(str(path))
    assert [label for label, _ in records] == ["ethanol", "list.smi#2"]
    assert records[0][1].GetNumAtoms() == 3


def test_read_sdf_keeps_3d_stereo(tmp_path):
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    mol.SetProp("_Name", "alanine")
    path = tmp_path / "ala.SDF"
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.write(Chem.MolFromSmiles("CCO"))
    writer.close()
    records = read_structure_file(str(path))
    assert [label for label, _ in records] == ["alanine", "ala.SDF#2"]
    stereo = Chem.FindMolChiralCenters(records[0][1], useLegacyImplementation=False)
    assert len(stereo) == 1 and stereo[0][1] in ("R", "S")
    assert Chem.MolToSmiles(Chem.RemoveHs(records[0][1])) == \
        Chem.MolToSmiles(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))


def test_read_xyz_methanol(tmp_path):
    path = tmp_path / "meoh.xyz"
    path.write_text(
        "6\nmethanol\nC 0.0 0.0 0.0\nO 1.43 0.0 0.0\nH -0.36 1.03 0.0\n"
        "H -0.36 -0.51 0.89\nH -0.36 -0.51 -0.89\nH 1.75 0.9 0.0\n")
    records = read_structure_file(str(path))
    assert len(records) == 1
    assert Chem.MolToSmiles(Chem.RemoveHs(records[0][1])) == "CO"


def test_unsupported_format_without_openbabel(tmp_path):
    path = tmp_path / "x.zzz"
    path.write_text("junk")
    try:
        import openbabel  # noqa: F401
    except ImportError:
        with pytest.raises(ValueError, match="Supported formats"):
            read_structure_file(str(path))


# --- naming ----------------------------------------------------------------

@pytest.fixture(scope="module")
def namer():
    import chem_name
    return chem_name


@needs_orthonym
def test_ethanol(namer):
    assert namer.iupac_name("CCO") == "ethanol"


@needs_orthonym
def test_aspirin(namer):
    assert namer.iupac_name("CC(=O)Oc1ccccc1C(=O)O") == \
        "2-(acetyloxy)benzoic acid"


@needs_orthonym
def test_stereo_descriptor(namer):
    assert namer.iupac_name("C[C@H](O)CC") == "(2S)-butan-2-ol"


@needs_orthonym
def test_undefined_stereo(namer):
    row = namer.name_records(["CC(O)CC"])[0]
    assert row["name"] == "butan-2-ol"
    assert row["undefined_stereo"] == 1
    assert namer.name_records(["C[C@H](O)CC"])[0]["undefined_stereo"] == 0
    assert namer.name_records(["CC=CC"])[0]["undefined_stereo"] == 1


@needs_orthonym
def test_abstain(namer):
    row = namer.name_records(["F[Xe]F"])[0]
    assert row["name"] is None
    assert row["reason"]
    assert row["tier"] == "abstain"


@needs_orthonym
def test_cli_exit_codes(tmp_path):
    def run(*args):
        return subprocess.run([sys.executable, str(SCRIPT), *args],
                              capture_output=True, text=True)

    ok = run("CCO")
    assert ok.returncode == 0 and ok.stdout.strip() == "ethanol"
    assert run("F[Xe]F").returncode == 1
    assert run(str(tmp_path / "missing.sdf"), "-t", "file").returncode == 2


def test_cli_missing_orthonym_exit_code():
    """Without orthonym installed the CLI must exit 2 with install help."""
    if HAS_ORTHONYM:
        pytest.skip("orthonym is installed")
    result = subprocess.run([sys.executable, str(SCRIPT), "CCO"],
                            capture_output=True, text=True)
    assert result.returncode == 2
    assert "pip install orthonym" in result.stderr
