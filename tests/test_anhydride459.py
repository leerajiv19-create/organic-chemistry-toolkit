"""Ordered acyl opening and benzylic substitution, not interchangeable donors."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._anhydride459 import _BASE, _WATER, _ESTER, _ETHER
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410 import origins


RING = "O=C1OC(=O)c2ncccc21"
HALO = "O=C1OC(=O)c2ccc(CCl)cc21"
WILLIAMSON = "Williamson ether synthesis"


@pytest.mark.parametrize("name,donor", [(_BASE, "[18OH-]"), (_WATER, "[18OH2]")])
def test_distinct_oxygen_origins(name, donor):
    start = "O=C1[17O]C(=O)c2ncccc21"
    products = {"O=C([17OH])c1cccnc1C(=O)[18OH]", "O=C([18OH])c1cccnc1C(=O)[17OH]"}
    report = octk.reaction_outcomes(start, name, donor)
    assert set(report["outcomes"]) == {(Chem.CanonSmiles(x),) for x in products}
    assert not report["major_outcomes"]
    for x in products:
        target = Chem.CanonSmiles(x)
        pair = start, donor
        assert origins.verify(_step(pair, name, target, "oxygen"), pair, target)
        assert any(row["forward_reaction"] == name and row["forward_status"] == "exact_match"
                   and set(row["precursors"]) == set(map(Chem.CanonSmiles, pair))
                   for row in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("name,donor", [(_BASE, "[OH-]"), (_WATER, "O")])
def test_converging_unlabelled_acyl_sites(name, donor):
    assert octk.reaction_outcomes(RING, name, donor)["outcomes"] == [("O=C(O)c1cccnc1C(=O)O",)]
    symmetric = octk.reaction_outcomes("O=C1OC(=O)c2ccccc21", name, donor)
    assert symmetric["outcomes"] == [("O=C(O)c1ccccc1C(=O)O",)]


@pytest.mark.parametrize("face", ["@", "@@"])
def test_half_ester_sites_retain_alcohol_stereo(face):
    arm = f"C[C{face}H]([18O]C(=O)"
    report = octk.reaction_outcomes(RING, _ESTER, f"C[C{face}H]([18OH])CC")
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {(Chem.CanonSmiles(arm + ring + "C(=O)O)CC"),)
                                      for ring in ("c1ncccc1", "c1cccnc1")}


@pytest.mark.parametrize("name,donor", [(_BASE, "[OH-]"), (_WATER, "O")])
def test_ordered_stock_on_benzene_ring(name, donor):
    target = Chem.CanonSmiles("CC[18O]Cc1ccc(C(=O)O)c(C(=O)O)c1")
    stock = [HALO, donor, "CC[18OH]"]
    plan = octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
                                   max_steps=2, max_nodes=30, forward_depth=0, show=False)
    a, b = plan["steps"].itertuples()
    assert [a.reaction, b.reaction] == [name, _ETHER]
    assert a.forward_product in b.inputs and b.forward_product == target
    assert {v[1] for v in b.route_origins.values()} == set(map(Chem.CanonSmiles, (HALO, stock[-1])))
    for row in (a, b):
        step = _step(row.inputs, row.reaction, row.forward_product, "ordered")
        assert origins.verify(step, row.inputs, row.forward_product)


def test_labelled_chloride_and_ether_oxygen():
    result = octk.reaction_outcomes("[37Cl]Cc1ccccc1", _ETHER, "[13CH3][18OH]")
    assert result["outcomes"] == [("[13CH3][18O]Cc1ccccc1", "[37ClH]")]


@pytest.mark.parametrize("name,left,right", [
    (_BASE, RING, "O"), (_WATER, RING, "[OH-]"), (_BASE, RING, "[Na+].[OH-]"),
    (_BASE, "CC(=O)OC(C)=O", "[OH-]"), (_WATER, "O=C1CCC(=O)O1", "O"),
    (_WATER, "O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc21", "O"),
    (_ESTER, RING, "C[O-]"), (_ESTER, RING, "CC(C)(C)O"),
    (_ESTER, RING, "NCCO"), (_ESTER, RING, "OCCO"),
    (WILLIAMSON, "CO", HALO), ("phenol Williamson synthesis", "Oc1ccccc1", HALO),
    (_ETHER, HALO, "CO"), (_ETHER, "ClCc1ccccc1C(=O)O", "CO"),
    (_ETHER, "ClCc1ccccc1", "C[O-]"), (_ETHER, "ClCc1ccccc1", "CC(O)C"),
    (_ETHER, "ClCc1ccccc1", "OCCO"), (_ETHER, "ClCc1ccccc1", "NCCO"),
    (_ETHER, "ClCc1ccccc1", "OCCS"), (_ETHER, "ClCc1ccccc1", "CO.CC"),
    (_ETHER, "ClCc1ccc(CCl)cc1", "CO"), (_ETHER, "ClCc1ccc(O)cc1", "CO"),
    (_ETHER, "Clc1ccccc1", "CO"), (_ETHER, "CC(Cl)c1ccccc1", "CO"),
    (_ETHER, "BrCc1ccccc1", "CO"), (_ETHER, "C=CCCl", "CO"),
])
def test_partner_and_competition_guards(name, left, right):
    assert not octk.reaction_outcomes(left, name, right)["outcomes"]
