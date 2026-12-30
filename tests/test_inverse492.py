"""One-step hypotheses must earn their place in exact-stock routes."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def cuts(target, reaction):
    return {tuple(sorted(row["precursors"])) for row in octk.retrosynthesis(target, return_details=True)
            if row["forward_reaction"] == reaction and row["forward_status"] == "exact_match"}


def plan(target, stock, **options):
    settings = dict(max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
                    strict_stereo=True, stock_only=True, carbon_stock=True,
                    review_competition=True, show=False)
    return octk.plan_retrosynthesis(target, stock, **(settings | options))


@pytest.mark.parametrize("amine,attached", [
    ("C[15NH2]", "C[15NH]"), ("CC[15NH]C", "CC[15N](C)"),
    ("C1COCCN1", "C1COCCN1"), ("C[C@H](F)CN", "C[C@H](F)CN")])
@pytest.mark.parametrize("arm", ["Cc1ccccc1", "C(C)(C)C", "CC1c2ccccc2-c2ccccc21"])
def test_mask_removal_preserves_nitrogen_and_remote_stereo(amine, attached, arm):
    name = {"Cc1ccccc1": "Cbz amine deprotection", "C(C)(C)C": "Boc deprotection",
            "CC1c2ccccc2-c2ccccc21": "Fmoc deprotection"}[arm]
    assert cuts(amine, name) == {(Chem.CanonSmiles(attached + "C(=O)O" + arm),)}


@pytest.mark.parametrize("amine", ["CN(C)C", "C[NH2+]CC", "CNC(=O)C", "CNS(=O)(=O)C", "NN"])
def test_no_mask_on_unavailable_site(amine):
    for name in ("Cbz amine deprotection", "Boc deprotection", "Fmoc deprotection"):
        assert not cuts(amine, name)


@pytest.mark.parametrize("arm", ["CC", "c1ccc(F)cc1", "Cc1ccccc1"])
def test_chloroformate_keeps_the_actual_arm(arm):
    goal = "C[C@@H](F)C[15N](C)[13C](=O)[18O]" + arm
    stock = ["C[C@@H](F)C[15NH]C", "Cl[13C](=O)[18O]" + arm]
    assert tuple(sorted(map(Chem.CanonSmiles, stock))) in cuts(goal, "acid chloride aminolysis")
    assert plan(goal, stock, max_steps=1, forward_depth=0)["found"]
    assert not plan(goal, [stock[0], "COC(=O)Cl"], max_steps=1)["found"]


@pytest.mark.parametrize("target", ["O=C1NCCO1", "CNC(=O)NC", "CC(C)(C)OC(=O)NC", "COC(=O)NOC"])
def test_no_implausible_chloroformate(target):
    assert not cuts(target, "acid chloride aminolysis")


def test_release_after_reduction_then_recapture():
    masked = "CN(CCCC=O)C(=O)OCc1ccccc1"
    donor = "CCOC(=O)Cl"
    target = "CCOC(=O)N(C)CCCCO"
    release = "Cbz amine deprotection"
    assert not octk.reaction_outcomes(masked, release)["outcomes"]
    steps = plan(target, [masked, donor])["steps"]
    assert steps.reaction.tolist() == ["NaBH4 aldehyde reduction", release, "acid chloride aminolysis"]
    assert Counter(ref[1] for ref in steps.iloc[-1].route_origins.values()) == {
        Chem.CanonSmiles(masked): 5, Chem.CanonSmiles(donor): 3}
    for restriction in (dict(max_steps=2), dict(exclude=[release]), dict(protection=False)):
        assert not plan(target, [masked, donor], **restriction)["found"]


@pytest.mark.parametrize("goal,name", [("CC[13C](=[18O])O", "ester hydrolysis"),
                                       ("CC[13CH2][18OH]", "LiAlH4 ester reduction")])
def test_representative_ester_does_not_replace_actual_feed(goal, name):
    base = "CC[13C](=[18O])O"
    assert {(Chem.CanonSmiles(base + arm),) for arm in ("C", "CC")} <= cuts(goal, name)
    feed = base + "[13CH2]CC"
    step, = plan(goal, [feed], max_steps=1, final_reaction=name, forward_depth=0)["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert Chem.CanonSmiles("O[13CH2]CC") in step.coproducts


def test_prepared_acid_chloride_needs_activation():
    target = "COC(=O)c1ccccc1"
    stock = ["CO", "O=C(O)c1ccccc1", "O=S(Cl)Cl"]
    final = "alcohol acylation with acid chloride"
    result = plan(target, stock, max_steps=2, final_reaction=final, exclude=["esterification"])
    a, b = result["steps"].itertuples()
    assert a.reaction == "carboxylic acid activation with thionyl chloride"
    assert a.product in b.inputs and b.reaction == final
    assert not plan(target, stock, max_steps=1, final_reaction=final)["found"]


def test_phenyl_chloroformate_prefers_complete_coproduct_after_filters():
    target = "CCNC(=O)Oc1ccccc1"
    feeds = ["CCN", "O=C(Cl)Oc1ccccc1"]
    step, = plan(target, feeds, max_steps=1, forward_depth=0)["steps"].itertuples()
    assert step.reaction == "primary amine capture of phenyl chloroformate"
    assert step.coproducts == ("Cl",)
    generic = "acid chloride aminolysis"
    assert plan(target, feeds, max_steps=1, forward_depth=0, final_reaction=generic)["found"]
