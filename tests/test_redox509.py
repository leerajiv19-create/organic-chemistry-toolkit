import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _diol509 as d, _reduction_extent as r
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("name,feed,goal", [
    (r._DIAMIDE, "CNC(=O)[C@H](F)C[13C](=O)N(C)C", "CNC[C@H](F)C[13CH2]N(C)C"),
    (r._DIAMIDE, "NC(=O)CCC(N)=O", "NCCCCN"),
    (r._IMIDE, "O=[13C]1CCC(=O)[15NH]1", "[13CH2]1CCC[15NH]1"),
    (r._IMIDE, "CCN1C(=O)CCCC1=O", "CCN1CCCCC1"),
])
def test_exhaustive_not_partial(name, feed, goal):
    source = Chem.CanonSmiles(feed)
    assert octk.reaction_outcomes(source, name)["outcomes"] == [(Chem.CanonSmiles(goal),)]
    mono = "LiAlH4 amide reduction"
    for partial, in octk.reaction_outcomes(source, mono)["outcomes"]:
        assert not _step((source,), mono, partial, "extent")


@pytest.mark.parametrize("feed", [
    "O=C1CCC(=O)O1", "O=C1C=CC(=O)N1", "O=C1CCC(=O)N1CC#N",
    "COC(=O)CC(N)=O", "NC(=O)CC(C(N)=O)C(N)=O", "O=C1CCC(=O)N1CCBr"])
def test_competing_or_wrong_acyl_groups(feed):
    for name in (r._IMIDE, r._DIAMIDE):
        assert not octk.reaction_outcomes(feed, name)["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_terminal_diol_carbon_and_oxygen(tag):
    source = f"C[C{tag}]([18OH])([13CH2][17OH])[C@H](F)CC"
    products = ("CC(=[18O])[C@H](F)CC", "[13CH2]=[17O]")
    assert octk.reaction_outcomes(source, d._CLEAVE)["outcomes"] == [
        tuple(sorted(map(Chem.CanonSmiles, products)))]


@pytest.mark.parametrize("feed", ["OCCO", "CC(O)CO", "OCCC(O)(C)C", "OCC(O)(CO)C", "OCC(O)(C)CN"])
def test_not_a_single_primary_tertiary_diol(feed):
    assert not octk.reaction_outcomes(feed, d._CLEAVE)["outcomes"]


def test_couple_before_reducing_both_amides():
    stock = ["CNC(=O)CCC(=O)O", "CCN(C)"]
    goal = "CNCCCCN(C)CC"
    def plan(steps, **options):
        return octk.plan_retrosynthesis(goal, stock, max_steps=steps, max_nodes=30, forward_depth=0,
            stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
            first_match=True, show=False, **options)
    first, last = plan(2)["steps"].itertuples()
    assert first.reaction == "amide formation" and last.reaction == r._DIAMIDE
    assert first.product in last.inputs and len(last.route_origins) == 8
    assert not plan(1)["found"]
    assert not plan(2, exclude=[r._DIAMIDE])["found"]
