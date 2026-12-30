"""Preserve the drawn site, exact carbon donor and N isotope identities."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _nitrogen504 as n


def test_labelled_ammonia_and_both_nitriles():
    donor = "[15NH3]"
    feed = "C[C@H](C#N)CC[13C]#N"
    goals = ("C[C@H](C(=N)[15NH2])CC[13C]#N", "C[C@H](C#N)CC[13C](=N)[15NH2]")
    outcomes = {(Chem.CanonSmiles(g),) for g in goals}
    report = octk.reaction_outcomes(feed, n._AMIDINE, donor, explain=True)
    assert set(report["outcomes"]) == outcomes and not report["major_outcomes"]
    for goal in goals:
        plan = octk.plan_retrosynthesis(goal, [feed, donor], max_steps=1, stock_only=True,
            carbon_stock=True, forward_depth=0, final_reaction=n._AMIDINE, show=False)
        step, = plan["steps"].itertuples()
        assert step.check == "exact_match" and step.inputs == tuple(map(Chem.CanonSmiles, (feed, donor)))
        assert set(step.other_products) == outcomes - {(step.product,)}


def test_water_traps_labelled_arm():
    feed = "Cc1cnc[15n]1[13C](c1ccccc1)(c1ccccc1)c1ccccc1"
    product = "Cc1cnc[15nH]1"
    alcohol = "O[13C](c1ccccc1)(c1ccccc1)c1ccccc1"
    report = octk.reaction_outcomes(feed, n._TRITYL)
    assert report["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, (product, alcohol))))]
    plan = octk.plan_retrosynthesis(product, [feed], max_steps=1, stock_only=True,
        carbon_stock=True, forward_depth=0, final_reaction=n._TRITYL, show=False)
    step, = plan["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert step.coproducts == (Chem.CanonSmiles(alcohol),)


@pytest.mark.parametrize("feed", ["C#N", "COC(=O)CC#N", "C=CC#N", "BrCC#N",
                                  "N#Cc1ccc(F)cc1", "N#Cc1cccc(Cl)n1"])
def test_ammonia_competition(feed):
    assert not octk.reaction_outcomes(feed, n._AMIDINE, "N")["outcomes"]


@pytest.mark.parametrize("mask", ["Cc1ccccc1", "C(c1ccccc1)c1ccccc1",
                                  "C(c1ccccc1)(c1ccccc1)c1ccc(OC)cc1"])
def test_require_unsubstituted_triphenylmethyl(mask):
    assert not octk.reaction_outcomes("Cc1cncn1" + mask, n._TRITYL)["outcomes"]
