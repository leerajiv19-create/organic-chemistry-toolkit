"""Two-stage routes: never substitute the counterion, isotope or amine."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._ordered_transfer455 import _ACTIVATE, _CAPTURE, _NCS

CDI = "O=C(n1ccnc1)n1ccnc1"
ADDITION = "primary amine addition to acyl isothiocyanate"


@pytest.mark.parametrize("target,stock,order", [
    ("CCC(=O)NC(=S)Nc1ccccc1", ["CCC(=O)Cl", "N#C[S-]", "Nc1ccccc1"], [_NCS, ADDITION]),
    ("CC(=O)[15NH][13C](=[34S])NCC", ["CC(=O)Cl", "[15N]#[13C][34S-]", "CCN"], [_NCS, ADDITION]),
    ("CCO[13C](=O)NCC", ["CCO", "O=[13C](n1ccnc1)n1ccnc1", "CCN"], [_ACTIVATE, _CAPTURE]),
    ("C[C@H](OC(=O)NC)CC", ["C[C@H](O)CC", CDI, "CN"], [_ACTIVATE, _CAPTURE]),
    ("C[C@@H](OC(=O)NC)CC", ["C[C@@H](O)CC", CDI, "CN"], [_ACTIVATE, _CAPTURE]),
])
def test_two_stage_transfer(target, stock, order):
    plan = octk.plan_retrosynthesis(target, stock, max_steps=2, stock_only=True, carbon_stock=True,
                                   forward_depth=0, show=False)
    steps = list(plan["steps"].itertuples())
    assert [s.reaction for s in steps] == order
    assert steps[0].forward_product in steps[1].inputs
    assert steps[1].forward_product == Chem.CanonSmiles(target)
    assert {v[1] for v in steps[1].route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("name,first,second", [
    (_NCS, "CC(=O)Cl", "N#CS"), (_NCS, "CC(=O)Cl", "[K+].N#C[S-]"),
    (_NCS, "CC(=O)Cl", "N#C[O-]"), (_NCS, "ClC(=O)CCC(=O)Cl", "N#C[S-]"),
    (_NCS, "NCCC(=O)Cl", "N#C[S-]"), (_NCS, "OCCC(=O)Cl", "N#C[S-]"),
    (_ACTIVATE, "CC(C)(C)O", CDI), (_ACTIVATE, "OCCO", CDI),
    (_ACTIVATE, "NCCO", CDI), (_ACTIVATE, "CCO", "O=C(n1ccnc1)OC"),
    (_CAPTURE, "CCOC(=O)n1ccnc1", "CNC"), (_CAPTURE, "CCOC(=O)n1ccnc1", "NCCN"),
    (_CAPTURE, "CCOC(=O)n1ccnc1", "NCCO"), (_CAPTURE, "CCOC(=O)n1ccnc1", "C[NH3+]"),
])
def test_competing_or_wrong_partners(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]


def test_no_mirror_or_missing_donor():
    for stock in (["C[C@@H](O)CC", CDI, "CN"], ["C[C@H](O)CC", "CN"]):
        assert not octk.plan_retrosynthesis("C[C@H](OC(=O)NC)CC", stock, max_steps=2,
                                           stock_only=True, carbon_stock=True, show=False)["found"]


def test_explicit_chloride_and_labelled_alcohol():
    assert octk.reaction_outcomes("CC(=O)[37Cl]", _NCS, "N#C[S-]")["outcomes"] == [
        ("CC(=O)N=C=S", "[37Cl-]")]
    assert octk.reaction_outcomes("CC[18OH]", _ACTIVATE, CDI)["outcomes"] == [
        ("CC[18O]C(=O)n1ccnc1", "c1c[nH]cn1")]
