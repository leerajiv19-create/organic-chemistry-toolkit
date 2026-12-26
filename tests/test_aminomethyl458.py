"""Intermolecular Mannich: exact methylene donor, competition and atom flow."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._aminomethyl458 import _CAPTURE, _FORM
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410 import origins


def _plan(target, stock):
    return octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
                                    strict_stereo=True, max_steps=2, max_nodes=30,
                                    forward_depth=0, show=False)


@pytest.mark.parametrize("ring,expected", [
    ("Oc1ccccc1", ["Oc1ccccc1CN(C)C", "Oc1ccc(CN(C)C)cc1", "CN(C)COc1ccccc1"]),
    ("Cc1ccc(O)cc1", ["Cc1cc(CN(C)C)c(O)cc1", "Cc1ccc(OCN(C)C)cc1"]),
    ("Oc1c(C)cc(C)cc1C", ["CN(C)COc1c(C)cc(C)cc1C"]),
    ("Cn1cccc(O)c1=O", ["Cn1ccc(CN(C)C)c(O)c1=O", "Cn1c(CN(C)C)ccc(O)c1=O",
                       "Cn1cccc(OCN(C)C)c1=O"]),
])
def test_distinct_open_sites_and_water(ring, expected):
    result = octk.reaction_outcomes("CN(C)CO", _CAPTURE, ring)
    assert set(result["outcomes"]) == {(Chem.CanonSmiles(x), "O") for x in expected}
    assert not result["major_outcomes"]
    for x in expected:
        target = Chem.CanonSmiles(x)
        pair = ("CN(C)CO", ring)
        step = _step(pair, _CAPTURE, target, "site check")
        assert origins.verify(step, pair, target)


@pytest.mark.parametrize("target", [
    "Oc1ccccc1[13CH2]N1CCCCC1", "Oc1ccc([13CH2]N2CCCCC2)cc1", "c1ccccc1O[13CH2]N1CCCCC1",
])
def test_isotope_stock_and_replay(target):
    stock = ["[13CH2]=O", "N1CCCCC1", "Oc1ccccc1"]
    first, last = _plan(target, stock)["steps"].itertuples()
    assert [first.reaction, last.reaction] == [_FORM, _CAPTURE]
    assert first.forward_product in last.inputs and last.forward_product == Chem.CanonSmiles(target)
    mol = Chem.MolFromSmiles(last.forward_product)
    bridge, = [a for a in mol.GetAtoms() if a.GetIsotope() == 13]
    assert last.route_origins[bridge.GetIdx()][1] == Chem.CanonSmiles(stock[0])
    assert {v[1] for v in last.route_origins.values()} == set(map(Chem.CanonSmiles, stock))
    assert not _plan(target, ["C=O", *stock[1:]])["found"]


@pytest.mark.parametrize("face", ["@", "@@"])
def test_oxygen_identity_and_remote_stereo(face):
    amine = f"C[C{face}H](F)C[15NH]C"
    middle = Chem.CanonSmiles(f"C[C{face}H](F)C[15N](C)[13CH2][18OH]")
    assert octk.reaction_outcomes(amine, _FORM, "[13CH2]=[18O]")["outcomes"] == [(middle,)]
    result = octk.reaction_outcomes(middle, _CAPTURE, "[17OH]c1ccccc1")
    # Keep the original neighbor order around the remote center.
    prefix = f"C[C{face}H](F)C[15N](C)[13CH2]"
    expected = [prefix + x for x in ("c1ccccc1[17OH]", "c1ccc([17OH])cc1", "[17O]c1ccccc1")]
    assert set(result["outcomes"]) == {
        tuple(sorted((Chem.CanonSmiles(x), "[18OH2]"))) for x in expected}


@pytest.mark.parametrize("amine,aldehyde", [
    ("CN", "C=O"), ("CN(C)C", "C=O"), ("CC(=O)NC", "C=O"),
    ("C[NH2+]C", "C=O"), ("CNc1ccccc1", "C=O"), ("N1CC1", "C=O"),
    ("CNCCO", "C=O"), ("CNCCN", "C=O"), ("CNC", "CC=O"),
    ("CNC", "CO"), ("CNC", "C=O.O"), ("CNC", "C(=O)O"),
])
def test_requires_free_secondary_amine_and_exact_formaldehyde(amine, aldehyde):
    assert not octk.reaction_outcomes(amine, _FORM, aldehyde)["outcomes"]


@pytest.mark.parametrize("donor,ring", [
    ("CNC", "Oc1ccccc1"), ("CN(C)CCO", "Oc1ccccc1"), ("CN(C)COC", "Oc1ccccc1"),
    ("CN(C)CO", "COc1ccccc1"), ("CN(C)CO", "Oc1ccc(O)cc1"),
    ("CN(C)CO", "Nc1ccc(O)cc1"), ("CN(C)CO", "Oc1cccnc1"),
    ("CN(C)CO", "O=c1[nH]cccc1O"), ("CN(C)CO", "Oc1ccc(C=O)cc1"),
    ("CN(C)CO", "[O-]c1ccccc1"), ("CN(C)CO", "Oc1ccccc1.C"),
])
def test_no_hidden_donor_or_unmodeled_nucleophile(donor, ring):
    assert not octk.reaction_outcomes(donor, _CAPTURE, ring)["outcomes"]


def test_meta_and_missing_donor_are_not_exact_matches():
    step = _step(("CN(C)CO", "Oc1ccccc1"), _CAPTURE, "CN(C)Cc1cccc(O)c1", "meta")
    assert not step or step["check"] != "exact_match"
    assert not _plan("CN(C)Cc1ccccc1O", ["CNC", "Oc1ccccc1"])["found"]
