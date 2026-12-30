import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners511 as p
from organic_chemistry_toolkit.route_planner import _step

CLOSE = "tethered amine displacement"


def test_isotope_distinguishes_the_two_openings():
    result = octk.reaction_outcomes("CN(C)[13CH2]CCl", CLOSE)
    assert result["outcomes"] == [tuple(sorted((Chem.CanonSmiles("C[N+]1(C)[13CH2]C1"), "[Cl-]")))]
    report = octk.reaction_outcomes("C[N+]1(C)[13CH2]C1", p._OPEN, "[18OH]c1ccccc1")
    assert set(report["outcomes"]) == {
        (Chem.CanonSmiles(f"CN(C){chain}[18O]c1ccccc1"),) for chain in ("[13CH2]C", "C[13CH2]")}
    assert not report["major_outcomes"]


def test_explicit_ring_required():
    stock = ["CN(C)CCCl", "Oc1ccccc1"]
    goal = "CN(C)CCOc1ccccc1"
    assert not _step(tuple(stock[::-1]), "phenol Williamson synthesis", goal, "competition")

    def plan(limit, **extra):
        return octk.plan_retrosynthesis(goal, stock, max_steps=limit, max_nodes=30,
            forward_depth=1, strict_stereo=True, carbon_stock=True, stock_only=True,
            final_reaction=p._OPEN, first_match=True, review_competition=True, show=False, **extra)

    first, last = plan(2)["steps"].itertuples()
    assert first.reaction == CLOSE and first.product in last.inputs
    assert first.coproducts == ("[Cl-]",) and len(last.route_origins) == 10
    assert not plan(1)["found"]
    assert not plan(2, exclude=[CLOSE])["found"]


@pytest.mark.parametrize("feed", ["N1CC1", "CN1CC1", "C[N+]1(C)CCC1", "C[N+]1(C)C(C)C1"])
def test_only_unsubstituted_quaternary_ring(feed):
    assert not octk.reaction_outcomes(feed, p._OPEN, "Oc1ccccc1")["outcomes"]


@pytest.mark.parametrize("feed", ["Oc1ccc(N)cc1", "Oc1ccc(O)cc1", "CCO", "Oc1ccc(S)cc1"])
def test_unsafe_site_assumptions(feed):
    assert not octk.reaction_outcomes("C[N+]1(C)CC1", p._OPEN, feed)["outcomes"]


def test_prepare_phenol_before_transient_ion():
    plan = octk.plan_retrosynthesis("CCN(CC)CCOc1ccc(F)cc1",
        ["CCN(CC)CCBr", "CC(=O)Oc1ccc(F)cc1"], max_steps=3, max_nodes=30,
        forward_depth=1, strict_stereo=True, stock_only=True, carbon_stock=True,
        first_match=True, review_competition=True, final_reaction=p._OPEN, show=False)
    release, close, capture = plan["steps"].itertuples()
    assert close.reaction == CLOSE and close.coproducts == ("[Br-]",)
    assert set(capture.inputs) == {release.product, close.product}
