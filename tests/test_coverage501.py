"""Isotope destinations, competing capture and exact nitrile restoration."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _capture501 as c


def plan(goal, stock, name):
    return octk.plan_retrosynthesis(goal, stock, final_reaction=name, max_steps=1, max_nodes=30,
                                    forward_depth=0, first_match=True, strict_stereo=True, stock_only=True,
                                    carbon_stock=True, review_competition=True, show=False)


@pytest.mark.parametrize("name,feeds,goal,byproducts", [
    (c._IMIDAZOLINE, ("CC[13C]#[15N]", "NCCN"), "CC[13C]1=NCCN1", ("[15NH3]",)),
    (c._PYRAZOLE, ("CC(=[18O])C[13C]#[15N]", "NN"), "Cc1c[13c]([15NH2])[nH]n1", ("[18OH2]",)),
    (c._PEROXIDE, ("C[13C]#[15N]", "OO"), "C[13C]([15NH2])=O", ()),
    (c._DMF, ("Cc1c[nH]cc1C", "CN(C)[13CH]=O"), "Cc1c[nH]c([13CH]=O)c1C", ("CNC",)),
    (c._RIECHE, ("COc1ccccc1", "CO[13CH](Cl)Cl"), "COc1ccc([13CH]=O)cc1", ("CO", "Cl", "Cl")),
])
def test_labelled_replay(name, feeds, goal, byproducts):
    step, = plan(goal, feeds, name)["steps"].itertuples()
    assert step.product == Chem.CanonSmiles(goal)
    assert step.inputs == tuple(map(Chem.CanonSmiles, feeds))
    assert step.coproducts == byproducts
    if name in (c._DMF, c._RIECHE):
        assert Counter(ref[1] for ref in step.route_origins.values())[step.inputs[1]] == 1
    assert not plan(goal, feeds[:1], name)["found"]


@pytest.mark.parametrize("name", c._REDUCTIONS)
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_reduction_reverse_preserves_nitrogen_and_remote_center(name, tag):
    feed = f"CC[C{tag}H](C)[13C]#[15N]"
    goal = f"CC[C{tag}H](C)[13CH2][15NH2]"
    step, = plan(goal, [feed], name)["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert step.check == "exact_match"
    assert not plan(goal, [feed.replace("[15N]", "N")], name)["found"]


@pytest.mark.parametrize("name", c._REDUCTIONS)
@pytest.mark.parametrize("feed", ["N#CCCC#N", "C=CCC#N", "CC(=O)CC#N", "N#CCCC=O", "C#CCC#N"])
def test_reduction_conflicts(name, feed):
    assert not octk.reaction_outcomes(feed, name)["outcomes"]


@pytest.mark.parametrize("name,first,second", [
    (c._IMIDAZOLINE, "N#CCC#N", "NCCN"), (c._IMIDAZOLINE, "CCC#N", "NCCCN"),
    (c._IMIDAZOLINE, "COC(=O)CC#N", "NCCN"), (c._IMIDAZOLINE, "NN", "NCCN"),
    (c._PYRAZOLE, "CC(=O)CC#N", "CNN"), (c._PYRAZOLE, "CC(=O)CCC#N", "NN"),
    (c._PEROXIDE, "CCC#N", "[18OH]O"), (c._PEROXIDE, "CSCC#N", "OO"),
    (c._PEROXIDE, "C=CC#N", "OO"), (c._PEROXIDE, "CCC#N", "O"),
    (c._DMF, "c1ccccc1", "CN(C)C=O"), (c._DMF, "c1cc[nH]c1", "CN(C)C=[18O]"),
    (c._DMF, "c1cc[nH]c1", "COC(Cl)Cl"), (c._RIECHE, "c1ccccc1", "COC(Cl)Cl"),
    (c._RIECHE, "COc1ccccc1", "C[18O]C(Cl)Cl"),
])
def test_unsupported_combinations(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]


@pytest.mark.parametrize("name,first,second,goals", [
    (c._DMF, "c1ccc2[nH]ccc2c1", "CN(C)C=O",
     ("O=Cc1c[nH]c2ccccc12", "O=Cc1cc2ccccc2[nH]1")),
    (c._RIECHE, "COc1ccccc1", "COC(Cl)Cl", ("COc1ccc(C=O)cc1", "COc1ccccc1C=O")),
    (c._IMIDAZOLINE, "CCC#N", "[15NH2]CCN", ("CCC1=NCC[15NH]1", "CCC1=[15N]CCN1")),
])
def test_unranked_alternatives(name, first, second, goals):
    report = octk.reaction_outcomes(first, name, second, explain=True)
    assert len(report["outcomes"]) == 2 and not report["major_outcomes"]
    for goal in goals:
        step, = plan(goal, [first, second], name)["steps"].itertuples()
        assert len(step.other_products) == 1 and step.selectivity == "unranked"
        assert step.product == Chem.CanonSmiles(goal)


def test_oxindole_condensation_oxygen_in_water_and_no_assigned_geometry():
    feeds = ("[18O]=[13CH]c1ccccc1", "O=C1Cc2ccccc2N1")
    goal = "O=C1Nc2ccccc2C1=[13CH]c1ccccc1"
    step, = plan(goal, feeds, c._OXINDOLE)["steps"].itertuples()
    assert step.product == Chem.CanonSmiles(goal)
    assert step.coproducts == ("[18OH2]",)
    assert not octk.reaction_outcomes("CC=O", c._OXINDOLE, feeds[1])["outcomes"]
    assert not octk.reaction_outcomes(feeds[0], c._OXINDOLE, "O=C1CCCN1")["outcomes"]


@pytest.mark.parametrize("name", c._REDUCTIONS)
def test_ester_retention_requires_two_distinct_operations(name):
    feed = "COC(=O)CCC[13C](=O)[15NH2]"
    goal = "COC(=O)CCC[13CH2][15NH2]"
    options = dict(final_reaction=name, stock_only=True, carbon_stock=True, first_match=True,
                   forward_depth=0, strict_stereo=True, show=False)
    result = octk.plan_retrosynthesis(goal, [feed], max_steps=2, **options)
    first, last = result["steps"].itertuples()
    assert first.reaction == "amide dehydration"
    assert first.product == "COC(=O)CCC[13C]#[15N]"
    assert last.inputs == (first.product,) and last.product == goal
    assert not octk.plan_retrosynthesis(goal, [feed], max_steps=1, **options)["found"]
    assert not octk.plan_retrosynthesis(goal, [feed], max_steps=2,
                                        exclude=["amide dehydration"], **options)["found"]
