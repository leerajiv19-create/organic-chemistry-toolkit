from collections import Counter

import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._allyl_phenols import _CLAISEN
from organic_chemistry_toolkit.route_planner import _reduced_allyl_phenols


def plan(goal, feeds, limit=4, **options):
    return octk.plan_retrosynthesis(
        goal, feeds, max_steps=limit, max_nodes=30, forward_depth=1,
        first_match=True, stock_only=True, strict_stereo=True, carbon_stock=True,
        review_competition=True, final_reaction="alkene hydrogenation", show=False, **options)


@pytest.mark.parametrize("halogen", ["Br", "Cl", "I"])
def test_stocked_allyl_end_reversal(halogen):
    donor = "[13CH2]=CC" + halogen
    arene = "CC(=O)[18O]c1cc(F)ccc1"
    goal = "CC[13CH2]c1ccc(F)cc1[18OH]"
    route = plan(goal, [arene, donor])
    assert route["found"]
    release, capture, shift, reduction = route["steps"].itertuples()
    assert release.product in capture.inputs and capture.reaction == "phenol Williamson synthesis"
    assert shift.reaction == _CLAISEN and shift.inputs == (capture.product,)
    assert len(shift.other_products) == 1 and shift.selectivity == "unranked"
    assert reduction.inputs == (shift.product,) and reduction.forward_product == Chem.CanonSmiles(goal)
    assert Counter(ref[1] for ref in reduction.route_origins.values()) == {
        Chem.CanonSmiles(arene): 6, Chem.CanonSmiles(donor): 3}


def test_filters_and_step_budget():
    feeds = ["CC(=O)Oc1ccc(F)cc1", "C=CCBr"]
    goal = "CCCc1cc(F)ccc1O"
    assert plan(goal, feeds)["found"]
    assert not plan(goal, feeds, 3)["found"]
    assert not plan(goal, feeds, exclude=[_CLAISEN])["found"]
    assert not plan(goal, feeds[:1])["found"]


@pytest.mark.parametrize("arm", ["Br", "C=C", "C#C", "C=O", "C#N", "SC", "COC"])
def test_no_selective_hydrogenation_assumed(arm):
    goal = Chem.CanonSmiles(f"CCCc1cc({arm})ccc1O")
    feeds = {"C=CCBr", Chem.CanonSmiles(f"Oc1ccc({arm})cc1")}
    assert not list(_reduced_allyl_phenols(goal, Chem.MolFromSmiles(goal), feeds, {}))


def test_distal_label_does_not_become_terminal_methyl():
    goal = Chem.CanonSmiles("[13CH3]CCc1ccccc1O")
    feeds = {"[13CH2]=CCBr", "Oc1ccccc1"}
    assert not list(_reduced_allyl_phenols(goal, Chem.MolFromSmiles(goal), feeds, {}))
