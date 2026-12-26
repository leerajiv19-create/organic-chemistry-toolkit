"""Net workups must regenerate the exact feeds and trace retained atoms."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._ring466 import _IMIDE, _MALONATES, _REDUCTIONS
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410.origins import verify


def _plan(target, stock, n, **options):
    return octk.plan_retrosynthesis(
        target, stock, max_steps=n, max_nodes=50, stock_only=True, carbon_stock=True,
        strict_stereo=True, first_match=True, forward_depth=0, show=False, **options,
    )["steps"]


@pytest.mark.parametrize("name,alkyl", list(zip(_MALONATES, ("CC", "C"))))
@pytest.mark.parametrize("center,target", [
    ("[13CH](CC)", "CC[13CH2]C(=O)O"),
    ("C1(CCCC1)", "O=C(O)C1CCCC1"),
    ("C(C)(C[C@H](F)CC)", "CC[C@@H](F)CC(C)C(=O)O"),
])
def test_malonate_reverse_stock(name, alkyl, center, target):
    ester = alkyl + "OC(=O)" + center + "C(=O)O" + alkyl
    step, = _plan(target, [ester], 1, final_reaction=name).itertuples()
    assert step.forward_product == Chem.CanonSmiles(target)
    assert step.check == "exact_match"
    assert sorted(step.coproducts) == sorted(["O=C=O", alkyl + "O", alkyl + "O"])
    assert {v[1] for v in step.route_origins.values()} == {Chem.CanonSmiles(ester)}


def test_loss_of_either_acyl_arm_erases_alpha_stereo():
    start = "C[17O]C(=O)[C@](C)(CC)[13C](=[18O])OC"
    report = octk.reaction_outcomes(start, _MALONATES[1])
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {
        tuple(sorted(map(Chem.CanonSmiles, (acid, gas, "C[17OH]", "CO"))))
        for acid, gas in (("CCC(C)[13C](=[18O])O", "O=C=O"), ("CCC(C)C(=O)O", "O=[13C]=[18O]"))
    }


def test_two_independent_alkylations_and_no_enantiomer_claim():
    ester = "CCOC(=O)CC(=O)OCC"
    stock = [ester, "CCBr", "CBr"]
    first, second, last = _plan("CCC(C)C(=O)O", stock, 3).itertuples()
    assert first.reaction == second.reaction == "malonic ester alkylation"
    assert first.forward_product in second.inputs and second.forward_product in last.inputs
    assert last.reaction == _MALONATES[0]
    assert Counter(v[1] for v in last.route_origins.values()) == {ester: 2, "CCBr": 2, "CBr": 1}
    assert _plan("CC[C@H](C)C(=O)O", last.inputs, 1, final_reaction=last.reaction).empty
    assert _plan("CCC(C)C(=O)O", stock[:2], 3, final_reaction=last.reaction).empty


@pytest.mark.parametrize("face", ["@", "@@"])
def test_imide_stock_preserves_amine_stereo_and_ring_labels(face):
    stock = ("O=[13C]1CC(C)C(=O)O1", f"C[C{face}H]([15NH2])CC")
    imide = f"C[C{face}H]([15N]1[13C](=O)CC(C)C1=O)CC"
    target = f"C[C{face}H]([15N]1[13CH2]CC(C)C1)CC"
    first, last = _plan(target, stock, 2).itertuples()
    assert (first.reaction, last.reaction) == (_IMIDE, _REDUCTIONS[0])
    assert first.forward_product == Chem.CanonSmiles(imide) == last.inputs[0]
    assert verify(_step(stock, _IMIDE, imide, "test"), stock, imide)
    assert last.forward_product == Chem.CanonSmiles(target)
    assert Counter(v[1] for v in last.route_origins.values()) == {
        Chem.CanonSmiles(stock[0]): 5, Chem.CanonSmiles(stock[1]): 4,
    }


def test_imide_bridge_oxygen_and_aromatic_amine():
    result = octk.reaction_outcomes("O=C1CCC(=O)[17O]1", _IMIDE, "Nc1ccccc1")
    assert result["outcomes"] == [("O=C1CCC(=O)N1c1ccccc1", "[17OH2]")]


@pytest.mark.parametrize("name,start,target", [
    (_REDUCTIONS[0], "O=C1CCC(=O)N1", "N1CCCC1"),
    (_REDUCTIONS[1], "O=C1CC(C)CC(=O)N1CC", "CCN1CCC(C)CC1"),
    (_REDUCTIONS[1], "O=C1[C@H](C)CCC(=O)N1CC", "CCN1C[C@H](C)CCC1"),
])
def test_reduction_reverse_stock(name, start, target):
    step, = _plan(target, [start], 1, final_reaction=name).itertuples()
    assert step.forward_product == Chem.CanonSmiles(target)
    assert step.check == "exact_match"


@pytest.mark.parametrize("start", [
    "COC(=O)CC(=O)OC", "COC(=O)C(C)C(=O)OCC", "COC(=O)C(C)CC(=O)OC",
    "COC(=O)C(F)C(=O)OC", "COC(=O)C(CC(=O)OC)C(=O)OC", "COC(=O)C(C)C(=O)O",
])
def test_exclude_wrong_ester_or_other_hydrolysis(start):
    assert not octk.reaction_outcomes(start, _MALONATES[1])["outcomes"]


@pytest.mark.parametrize("amine", ["N", "CNC", "NN", "NC=O", "NCCO", "NCCN", "CN.C", "C[NH3+]"])
def test_require_free_primary_monoamine(amine):
    assert not octk.reaction_outcomes("O=C1CCC(=O)O1", _IMIDE, amine)["outcomes"]


@pytest.mark.parametrize("name,start,other", [
    (_IMIDE, "CC(=O)OC(C)=O", "CN"), (_IMIDE, "O=C1C=CC(=O)O1", "CN"),
    (_IMIDE, "O=C1CCCC(=O)O1", "CN"), (_REDUCTIONS[0], "O=C1CCCN1C", None),
    (_REDUCTIONS[0], "O=C1CCC(=O)N1CC#N", None), (_REDUCTIONS[0], "O=C1CCC(=O)N1Br", None),
    (_REDUCTIONS[1], "O=C1CCCC(=O)N1CC(=O)OC", None),
])
def test_unsupported_ring_or_competing_hydride_site(name, start, other):
    assert not octk.reaction_outcomes(start, name, other)["outcomes"]
