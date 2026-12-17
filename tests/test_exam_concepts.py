import random
import re

import pytest
import requests
from rdkit import Chem

from organic_chemistry_toolkit._exam_concepts import _concept


def test_seeded_acidity_order_is_independent_of_input_and_chain_length():
    rng = random.Random(4137)
    for _ in range(16):
        acid = "C" * rng.randint(2, 7) + "(=O)O"
        alcohol = "C" * rng.randint(1, 6) + "O"
        alkyne = "C" * rng.randint(1, 5) + "#C"
        alkane = "C" * rng.randint(2, 9)
        ordered = [acid, "Oc1ccccc1", alcohol, alkyne, alkane]
        result = _concept("acidity", rng.sample(ordered, len(ordered)))
        assert "Strongest to weakest acid: " + " > ".join(ordered) in result
        assert "Phenoxide" in result


@pytest.mark.parametrize("pair", [
    ["CCO", "CO"], ["CCO", "CC(=O)C"], ["CS", "Oc1ccccc1"],
    ["ClCC(=O)O", "BrCC(=O)O"], ["CC(O)C(=O)O", "CCO"],
    ["CC(=O)[O-]", "CCO"], ["CC(F)(F)O", "CCO"], ["CC#CC", "C#C"],
    ["CCN(CC)CC", "CCO"], ["C1=CC=CC=C1", "CCO"], ["[2H]OC", "CO"],
])
def test_uncertain_acidity_abstains_in_both_directions(pair):
    for structures in (pair, pair[::-1]):
        text = _concept("acidity", structures)
        assert "No acidity ranking" in text
        assert " > " not in text


def test_donor_indices_follow_input_and_explanation_matches_structure():
    text = _concept("acidity", ["OC(=O)C", "FC(F)(F)C(=O)O"])
    assert "donor atom 0" in text and "donor atom 6" in text
    assert "FC(F)(F)C(=O)O > OC(=O)C" in text and "withdraw" in text
    assert "alpha ketone" in _concept("acidity", ["CC(C)=O"])


def test_basicity_uses_conjugate_acid_order_and_abstains_on_overlap():
    text = _concept("basicity", ["Clc1cccnc1", "CCN", "n1ccccc1"])
    assert "CCN > n1ccccc1 > Clc1cccnc1" in text
    assert "COc1ccncc1 > COc1cccnc1" in _concept("basicity", ["COc1cccnc1", "COc1ccncc1"])
    for pair in (["CN", "CCN"], ["Nc1ccccc1", "n1ccccc1"], ["CN", "CC(=O)N"],
                 ["NCCN", "CN"], ["C[NH3+]", "NC"], ["NC", "NCC(F)(F)F"]):
        assert "No basicity ranking" in _concept("basicity", pair)


def test_simple_alkyl_stability_keeps_resonance_and_ties_out_of_rank():
    ions = ["C[C+](C)C", "C[CH+]C", "C[CH2+]", "[CH3+]"]
    assert " > ".join(ions) in _concept("carbocation stability", ions[::-1])
    for other in ["C=C[CH2+]", "[CH2+]c1ccccc1", "C[CH+]O", "[CH+]1CC1", "CC[CH2+]"]:
        assert " > " not in _concept("carbocation stability", ["C[CH2+]", other])


def test_aromaticity_distinguishes_interrupted_and_nonplanar_circuits():
    result = _concept("aromaticity", ["[CH-]1C=CC=C1", "C1C=CC=C1", "C1=CC=CC=CC=C1"])
    assert "aromatic. 6 π" in result
    assert "interrupts cyclic conjugation" in result and "nonplanar" in result


def test_seeded_unsaturated_chains_and_atom_order():
    rng = random.Random(781)
    for _ in range(30):
        left, right = rng.randint(1, 8), rng.randint(1, 8)
        bond, expected = rng.choice([("=", "sp2"), ("#", "sp")])
        text = _concept("hybridization", ["C" * left + bond + "C" * right])
        labels = re.findall(r"C(\d+): (sp[23]?) ", text)
        assert labels == [(str(i), expected if i in (left - 1, left) else "sp3")
                          for i in range(left + right)]
    assert "N3: sp2" in _concept("hybridization", ["CC(=O)N"])
    assert "C1: sp (linear)" in _concept("hybridization", ["C=C=C"])


@pytest.mark.parametrize("smiles, clue", [
    ("CC(=O)[O-]", "negative charge shifts"), ("CC(N)=O", "lone pair on atom 2"),
    ("C[N+](=O)[O-]", "nitro"), ("C1=CC=CC=C1", "aromatic ring"),
    ("C=C[CH2-]", "lone pair on 2"), ("[CH2+]C=C", "Move the 1=2 pi pair"),
    ("C=CC=C", "Conjugated"), ("CC=O", "C+ and O-"), ("CCO", "No supported"),
])
def test_resonance(smiles, clue):
    assert clue in _concept("resonance", [smiles])


def test_conformation_does_not_infer_an_unspecified_chair_or_torsion():
    assert "anti" in _concept("conformation", ["C(CC)C"])
    assert "anti" not in _concept("conformation", ["CC(C)C"])
    assert "equivalent" in _concept("conformation", ["C1CCCCC1"])
    assert "1,3-diaxial" in _concept("conformation", ["CC1CCCCC1"])
    assert "no specific chair" in _concept("conformation", ["CC1CCC(C)CC1"])
    assert "restricted" in _concept("conformation", ["CC(=O)N"])
    assert "No conformer ranked" in _concept("conformation", ["C/C=C/C"])


def test_seeded_naming_under_atom_permutation(monkeypatch):
    def offline(*args, **kwargs):
        pytest.fail("unexpected network request")

    monkeypatch.setattr(requests.sessions.Session, "request", offline)
    rng = random.Random(1021)
    for smiles, name in [("CC(C)C", "2-methylpropane"), ("CCCCO", "butan-1-ol"),
                         ("C/C=C/C", "(2E)-but-2-ene"), ("C/C=C\\C", "(2Z)-but-2-ene"),
                         ("CC(=O)O", "ethanoic acid")]:
        mol = Chem.MolFromSmiles(smiles)
        for _ in range(5):
            order = list(range(mol.GetNumAtoms()))
            rng.shuffle(order)
            alternate = Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)
            assert name in _concept("naming", [alternate])
    assert "No exact match" in _concept("naming", ["[13CH3]CO"])
    assert "valid SMILES" in _concept("naming", ["ethanol"])
    assert "connected" in _concept("acidity", ["CCO.O", "CC"])
    assert "Supply" in _concept("resonance", [])
