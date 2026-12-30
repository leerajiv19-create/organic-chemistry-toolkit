"""Require a real condensation partner and keep the reduction as a separate operation."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _indole507 as rules


@pytest.mark.parametrize("feed,product", [
    ("C[13CH]=[15NH]", "C[13CH2][15NH2]"),
    ("C[13C](C)=[15N]OC", "C[13CH](C)[15NH]OC"),
    ("C[13CH]=[15N]C", "C[13CH2][15NH]C"),
])
def test_reduced_isotopes_gain_hydrogen_without_radicals(feed, product):
    out = octk.reaction_outcomes(feed, "imine reduction")
    assert out["outcomes"] == [(Chem.CanonSmiles(product),)]


def test_ring_sides_are_distinguished_by_an_isotope():
    result = octk.reaction_outcomes("Cc1cc2ccccc2[nH]1", rules._CONDENSE, "[18O]=C1[13CH2]CNCC1")
    assert not result["major_outcomes"]
    assert set(result["outcomes"]) == {
        (Chem.CanonSmiles("Cc1[nH]c2ccccc2c1" + tail), "[18OH2]")
        for tail in ("C1=[13CH]CNCC1", "C1=CCNC[13CH2]1")}


@pytest.mark.parametrize("indole,ketone", [
    ("Cc1c(C)c2ccccc2[nH]1", "O=C1CCCCC1"),
    ("c1ccc2[nH]ccc2c1", "O=C1CCCC1"),
    ("c1ccc2[nH]ccc2c1", "O=C1CC(C)CCC1"),
    ("c1ccc2[nH]ccc2c1", "O=C1CCOCC1"),
    ("c1ccc2[nH]ccc2c1", "O=C1CCC(=O)CC1"),
])
def test_wrong_ring_or_blocked_site(indole, ketone):
    assert not octk.reaction_outcomes(indole, rules._CONDENSE, ketone)["outcomes"]


@pytest.mark.parametrize("stock,goal,reduction", [
    (["Cc1cc2ccccc2[nH]1", "O=C1CCNCC1"], "Cc1[nH]c2ccccc2c1C1CCNCC1", "alkene hydrogenation"),
    (["CC(=O)c1ccc(F)cc1", "C[18O][15NH2]"], "C[18O][15NH]C(C)c1ccc(F)cc1", "imine reduction"),
])
def test_each_operation_is_charged(stock, goal, reduction):
    def plan(steps, **options):
        return octk.plan_retrosynthesis(goal, stock, max_steps=steps, max_nodes=30,
            stock_only=True, carbon_stock=True, strict_stereo=True, first_match=True,
            review_competition=True, forward_depth=1, show=False, **options)

    first, last = plan(2)["steps"].itertuples()
    assert last.inputs == (first.product,) and last.reaction == reduction
    assert last.forward_product == Chem.CanonSmiles(goal)
    assert {ref[1] for ref in last.route_origins.values()} == set(map(Chem.CanonSmiles, stock))
    assert not plan(1)["found"]
    assert not plan(2, exclude=[reduction], via=first.product)["found"]
