"""Tests for chem_explain.py. None of these need network access."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "chem_explain.py"

try:
    import orthonym  # noqa: F401
    HAS_ORTHONYM = True
except ImportError:
    HAS_ORTHONYM = False

try:
    import py2opsin  # noqa: F401
    HAS_OPSIN = True
except ImportError:
    HAS_OPSIN = False

needs_orthonym = pytest.mark.skipif(
    not HAS_ORTHONYM, reason="orthonym is not installed")
needs_opsin = pytest.mark.skipif(
    not HAS_OPSIN, reason="py2opsin is not installed")


@pytest.fixture(scope="module")
def explain():
    import chem_explain
    return lambda text, **kw: chem_explain.explain(
        text, allow_network=False, **kw)


def _prefix_stems(tree):
    return {(p["parent_stem"], tuple(p["locants"])) for p in tree["prefixes"]}


@needs_orthonym
@needs_opsin
def test_e_alkene_matches_pin_with_tree(explain):
    data = explain("(4E)-3-chlorohex-4-en-1-ol")
    assert data["opsin_parsed"] and data["resolved_by"] == "opsin"
    assert data["matches_pin"] is True
    assert data["same_structure"] and data["pin_roundtrip_ok"]
    tree = data["tree"]
    assert tree["decomposed"]
    assert ("chloro", (3,)) in _prefix_stems(tree)
    assert tree["unsaturation_locants"]["double"] == [4]
    assert tree["suffix"] == "ol" and tree["stereo"] == "(4E)-"
    assert tree["iupac_section_cite"]
    cip = [s["cip"] for s in data["structure"]["stereo"]]
    assert cip == ["E"]
    assert data["structure"]["undefined_stereo"] == 1  # C3 is unspecified


@needs_orthonym
@needs_opsin
def test_missing_ez_is_reported_as_undefined(explain):
    data = explain("3-chlorohex-4-en-1-ol")
    assert data["pin"] == "3-chlorohex-4-en-1-ol"
    assert data["structure"]["undefined_stereo"] == 2
    assert data["structure"]["stereo"] == []


@needs_orthonym
@needs_opsin
def test_glycerol_is_not_the_pin(explain):
    data = explain("glycerol")
    assert data["pin"] == "propane-1,2,3-triol"
    assert data["matches_pin"] is False
    assert data["same_structure"] is True
    assert data["tree"]["multiplicative_prefix"] == "tri"
    assert data["tree"]["locants"] == [1, 2, 3]


@needs_orthonym
@needs_opsin
def test_acetoxy_vs_acetyloxy(explain):
    data = explain("2-acetoxybenzoic acid")
    assert data["pin"] == "2-(acetyloxy)benzoic acid"
    assert data["matches_pin"] is False
    assert data["same_structure"] is True
    assert data["pin_roundtrip_ok"] is True
    assert data["tree"]["decomposed"] is False


@needs_orthonym
def test_cip_agrees_with_name(explain):
    data = explain("CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O", input_type="smiles")
    assert data["pin"].startswith("(2R)-")
    centers = [s for s in data["structure"]["stereo"]
               if s["type"] == "center"]
    assert [c["cip"] for c in centers] == ["R"]
    assert data["tree"]["stereo"] == "(2R)-"
    assert data["matches_pin"] is None  # structure input: no name compare


@needs_orthonym
@needs_opsin
def test_caffeine_not_decomposed(explain):
    data = explain("caffeine")
    assert data["tree"]["decomposed"] is False
    assert data["structure"]["formula"] == "C8H10N4O2"


@needs_orthonym
def test_trivial_name_from_dictionary(explain):
    data = explain("aspirin")
    if data["opsin_parsed"]:
        pytest.skip("this OPSIN version parses 'aspirin'")
    assert data["resolved_by"] == "common_molecules"
    assert data["trivial_name"] is True


@needs_orthonym
def test_abstain_keeps_structure_facts(explain):
    data = explain("F[Xe]F")
    assert data["pin"] is None and data["reason"]
    assert data["structure"]["formula"] == "F2Xe"
    assert data["error"]


def _run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *args],
                          capture_output=True, text=True)


@needs_orthonym
def test_cli_exit_codes_and_json(tmp_path):
    ok = _run("glycerol", "--json", "--no-network")
    assert ok.returncode == 0
    assert json.loads(ok.stdout)["pin"] == "propane-1,2,3-triol"
    xe = _run("F[Xe]F")
    assert xe.returncode == 1 and "F2Xe" in xe.stdout
    bad = _run("notachemicalxyz", "--no-network")
    assert bad.returncode == 1
    assert _run(str(tmp_path / "missing.sdf"), "-t", "file").returncode == 2


@needs_orthonym
def test_cli_image(tmp_path):
    out = tmp_path / "ibu.png"
    result = _run("CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O", "--image", str(out))
    assert result.returncode == 0
    assert out.stat().st_size > 0


def test_exit_code_2_without_orthonym():
    if HAS_ORTHONYM:
        pytest.skip("orthonym is installed")
    result = _run("CCO")
    assert result.returncode == 2
