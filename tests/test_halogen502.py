"""Electrophilic ring substitution versus radical side-chain substitution."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _halogen502 as h


@pytest.mark.parametrize("name,x", list(zip(h._STEPS, ("Cl", "Br", "I"), strict=True)))
@pytest.mark.parametrize("sub", ("CO", "CC(=O)N", "N", "O"))
def test_ring_sites_and_exact_imide(name, x, sub):
    feed = sub + "c1ccccc1"
    donor = "O=C1CCC(=O)[15N]1" + x
    goals = [Chem.CanonSmiles(sub + "c1ccc(" + x + ")cc1"), Chem.CanonSmiles(sub + "c1ccccc1" + x)]
    residue = Chem.CanonSmiles("O=C1CCC(=O)[15NH]1")
    report = octk.reaction_outcomes(feed, name, donor, explain=True)
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {tuple(sorted((goal, residue))) for goal in goals}
    result = octk.plan_retrosynthesis(goals[0], [feed, donor], final_reaction=name,
        max_steps=1, first_match=True, forward_depth=0, stock_only=True, carbon_stock=True,
        review_competition=True, strict_stereo=True, show=False)
    step, = result["steps"].itertuples()
    assert step.coproducts == (residue,) and len(step.other_products) == 1
    assert step.selectivity == "unranked"
    assert {ref[1] for ref in step.route_origins.values()} == {Chem.CanonSmiles(feed)}


@pytest.mark.parametrize("feed", ("Cc1ccccc1", "Fc1ccccc1", "C=CCOc1ccccc1", "CSc1ccc(OC)cc1",
                                  "COc1ccc(C=O)cc1", "COc1ccc(CN)cc1", "COc1ccc(-c2ccco2)cc1"))
def test_non_donors_or_competition(feed):
    assert not octk.reaction_outcomes(feed, h._STEPS[1], "O=C1CCC(=O)N1Br")["outcomes"]


def test_ring_only_with_intact_donor():
    feed = "COc1ccc(C)cc1"
    name = h._STEPS[1]
    for reagent in ("BrBr", "O=C1CCC(=O)N1Cl", "O=C1CCCC(=O)N1Br"):
        assert not octk.reaction_outcomes(feed, name, reagent)["outcomes"]
    assert octk.reaction_outcomes(feed, name, "O=C1CCC(=O)N1[81Br]")["outcomes"] == [
        tuple(sorted((Chem.CanonSmiles("COc1ccc(C)cc1[81Br]"), "O=C1CCC(=O)N1")))]


def test_competing_donors_preserve_remote_configuration():
    feed = "CC[C@H](C)Oc1cccc(NC(C)=O)c1"
    products = octk.reaction_outcomes(feed, h._STEPS[0], "O=C1CCC(=O)N1Cl", explain=True)
    assert not products["major_outcomes"]
    rings = ("c1c(Cl)ccc(NC(C)=O)c1", "c1ccc(Cl)c(NC(C)=O)c1", "c1cccc(NC(C)=O)c1Cl")
    assert set(products["outcomes"]) == {
        tuple(sorted((Chem.CanonSmiles("CC[C@H](C)O" + ring), "O=C1CCC(=O)N1"))) for ring in rings}
