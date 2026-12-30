from collections import Counter
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk

BOC = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"
FEED = "c1ccccc1[13CH]=NC[C@H](F)COCc1ccccc1"
GOAL = "CC(C)(C)OC(=O)NC[C@H](F)CO"


def plan(goal=GOAL, feeds=(FEED, BOC), steps=3, **options):
    return octk.plan_retrosynthesis(goal, list(feeds), max_steps=steps, max_nodes=30,
        first_match=True, carbon_stock=True, stock_only=True, show=False, **options)


def test_exchange_before_hydrogenolysis():
    assert not octk.reaction_outcomes(FEED, "benzyl deprotection")["outcomes"]
    first, second, third = plan()["steps"].itertuples()
    assert first.reaction == "imine hydrolysis"
    assert first.coproducts == (Chem.CanonSmiles("O=[13CH]c1ccccc1"),)
    assert second.reaction == "explicit Boc2O amine protection"
    assert third.reaction == "benzyl deprotection"
    assert Counter(ref[1] for ref in third.route_origins.values()) == {
        Chem.CanonSmiles(FEED): 3, Chem.CanonSmiles(BOC): 5}


def test_stop_after_boc_transfer():
    result = plan(GOAL + "Cc1ccccc1", steps=2)
    assert tuple(result["steps"].reaction) == ("imine hydrolysis", "explicit Boc2O amine protection")


@pytest.mark.parametrize("kwargs", [{"steps": 2}, {"protection": False}, {"feeds": (FEED,)},
    {"exclude": ["imine hydrolysis"]}, {"exclude": ["benzyl deprotection"]},
    {"goal": GOAL.replace("@", "@@")}])
def test_no_skipped_steps_or_invented_donor(kwargs):
    assert not plan(**kwargs)["found"]
