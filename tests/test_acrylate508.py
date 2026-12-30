"""Conjugate capture keeps the actual ester arm through ether formation."""
from collections import Counter

import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._acrylate508 import _ETHER


@pytest.mark.parametrize("arm", ["C", "CC", "C(C)(C)C"])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_alcohol_oxygen_and_carbon_ids(arm, tag):
    feed = "[13CH2]=[13CH]C(=O)O" + arm
    partner = f"C[C{tag}H]([18OH])CC"
    goal = f"C[C{tag}H]([18O][13CH2][13CH2]C(=O)O{arm})CC"
    assert octk.reaction_outcomes(feed, _ETHER, partner)["outcomes"] == [(Chem.CanonSmiles(goal),)]
    route = octk.plan_retrosynthesis(goal, [feed, partner], max_steps=1, forward_depth=0,
        stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
        final_reaction=_ETHER, first_match=True, show=False)
    step, = route["steps"].itertuples()
    assert Counter(ref[1] for ref in step.route_origins.values()) == {
        Chem.CanonSmiles(feed): arm.count("C") + 3, Chem.CanonSmiles(partner): 4}


@pytest.mark.parametrize("feed,partner", [
    ("C=CC(=O)O", "CCO"), ("C=C(C)C(=O)OC", "CCO"), ("CC=CC(=O)OC", "CCO"),
    ("C=CC(=O)OC", "CC(C)(C)O"), ("C=CC(=O)OC", "OCCO"), ("C=CC(=O)OC", "NCCO"),
    ("C=CC(=O)OC", "Oc1ccccc1"), ("C=CC(=O)OC", "BrCCO"), ("C=CC(=O)OC", "OCC=O")])
def test_competing_sites(feed, partner):
    assert not octk.reaction_outcomes(feed, _ETHER, partner)["outcomes"]
