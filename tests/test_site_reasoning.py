import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._site_reasoning import _analyze, _summarize


def _sites(smiles):
    sites = _analyze(Chem.MolFromSmiles(smiles))
    assert json.loads(json.dumps(sites)) == sites
    assert all(s["evidence"] and s["atom"] >= 0 for s in sites)
    return sites


@pytest.mark.parametrize("smiles,kind", [
    ("O=C", "aldehyde"), ("CC=O", "aldehyde"), ("O=C1CCCC1", "ketone"),
    ("CC(=O)Cl", "acyl halide"), ("CC(=O)O", "carboxylic acid"),
    ("O=C1OCCC1", "ester"), ("COC=O", "ester"), ("O=C1NCCC1", "amide"),
    ("COC(=O)N", "carbamate"), ("CSC(C)=O", "thioester"),
    ("CC(=O)OC(C)=O", "anhydride"), ("NC(=O)N", "urea"),
])
def test_acyl_neighbors(smiles, kind):
    sites = _sites(smiles)
    assert {s["kind"] for s in sites if s["role"] == "electrophile"} == {kind}
    assert not any(s["kind"] == "amine" for s in sites)


@pytest.mark.parametrize("smiles,degree,clue,elimination", [
    ("CI", "methyl", "backside", False), ("CCBr", "primary", "backside", True),
    ("CC(C)(C)CCl", "primary", "crowds", False),
    ("BrC1CCCCC1", "secondary", "Ring", True),
    ("CC(C)(C)Br", "tertiary", "block", True),
    ("CCOS(=O)(=O)C", "primary", "backside", True),
])
def test_displacement_constraints(smiles, degree, clue, elimination):
    sites = _sites(smiles)
    center, = [s for s in sites if s["role"] == "electrophile"]
    leaving, = [s for s in sites if s["role"] == "leaving group"]
    assert center["kind"].startswith(degree) and clue in center["evidence"]
    assert leaving["center"] == center["atom"]
    assert any("elimination" in note for note in _summarize(sites)) == elimination


@pytest.mark.parametrize("smiles", ["Clc1ccccc1", "CCF", "CC", "*CCBr", "[CH2]CO"])
def test_out_of_scope(smiles):
    assert _sites(smiles) == []


def test_no_structure_or_query():
    assert _analyze(None) == _analyze(Chem.MolFromSmarts("C=O")) == _summarize([]) == []


def test_vinyl_halide_has_pi_bond_but_no_sp3_displacement():
    assert [s["kind"] for s in _sites("C=CBr")] == ["alkene"]


def test_protons_and_competing_sites():
    sites = _sites("CC(=O)CC(=O)OCC#C")
    assert [s["anchors"] for s in sites if s["kind"] == "alpha C-H"] == [[1], [1, 4]]
    assert {s["kind"] for s in sites} >= {"alkyne", "terminal alkyne C-H"}
    notes = " ".join(_summarize(sites))
    assert "ester" in notes and "ketone" in notes and "proton loss" in notes
    assert _sites("N#CCC#N")[0]["anchors"] == [1, 3]
    assert not any("proton loss" in n for n in _summarize(_sites("CC(=O)C")))
    assert not _summarize(_sites("CC(=O)[O-]"))
    assert not _summarize(_sites("C1CO1"))
    assert "epoxide" in " ".join(_summarize(_sites("CC1CO1")))
    assert "1,4" in " ".join(_summarize(_sites("C=CC(=O)C")))
    assert "reagent amounts" in " ".join(_summarize(_sites("C=CCC#C")))


def test_lone_pairs_and_protonation():
    assert {s["kind"] for s in _sites("NCCc1ccc(O)cc1")} >= {"amine", "phenol O-H"}
    assert not any(s["role"] == "nucleophile" for s in _sites("C[NH3+]"))
    assert {s["kind"] for s in _sites("C[O-]")} == {"anion"}
    assert "Several atoms" in " ".join(_summarize(_sites("NCCS")))


@pytest.mark.parametrize("smiles", ["C[C@H](Br)C/C=C/[C@@H](O)C", "C[C@@H](Br)C/C=C/[C@H](O)C",
                                    "CC(Br)CC=CC(O)C"])
def test_original_indices_and_stereo(smiles):
    mol = Chem.MolFromSmiles(smiles)
    before = Chem.MolToSmiles(mol)
    order = list(reversed(range(mol.GetNumAtoms())))
    sites = _analyze(mol)
    reverse = _analyze(Chem.RenumberAtoms(mol, order))
    assert sorted((s["kind"], order[s["atom"]]) for s in reverse) == sorted(
        (s["kind"], s["atom"]) for s in sites)
    explicit = _analyze(Chem.AddHs(mol))
    assert [(s["kind"], s["atom"]) for s in sites] == [(s["kind"], s["atom"]) for s in explicit]
    assert _summarize(reverse) == _summarize(sites)
    assert Chem.MolToSmiles(mol) == before
