"""Check atom destinations, reagent order and competing reaction sites."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _transfer480 as transfer
from organic_chemistry_toolkit._nitrogen_donors import _DIAZO, _WATER
from organic_chemistry_toolkit.route_planner import _step


def plan(goal, stock, depth=1, **options):
    return octk.plan_retrosynthesis(
        goal, stock, max_steps=depth, max_nodes=30, forward_depth=0, strict_stereo=True,
        stock_only=True, carbon_stock=True, first_match=True, review_competition=True,
        show=False, **options)


@pytest.mark.parametrize("tail", ["F", "C[C@H](F)C", "C[C@@H](F)C"])
@pytest.mark.parametrize("oxygen", ["", "17", "18"])
def test_water_supplies_the_oxygen_and_both_nitrogens_leave(tail, oxygen):
    site = "c1ccc(" + tail + ")cc1"
    water = f"[{oxygen}OH2]" if oxygen else "O"
    goal = (f"[{oxygen}OH]" if oxygen else "O") + site
    result = octk.reaction_outcomes("[15N]#[N+]" + site, _WATER, water, explain=True)
    row, = result["ranked_outcomes"]
    assert row["products"] == tuple(sorted((Chem.CanonSmiles(goal), "N#[15N]")))
    assert not result["major_outcomes"]
    refs = row["why"]["changes"]["product_origins"]
    assert Counter(ref for group in refs for ref in group) == Counter(
        (i, j) for i, feed in enumerate(("[15N]#[N+]" + site, water))
        for j in range(Chem.MolFromSmiles(feed).GetNumAtoms()))


def test_explicit_order_and_oxygen_source():
    stock = ["Nc1ccc(Br)cc1", "O=NO", "[18OH2]"]
    goal = "[18OH]c1ccc(Br)cc1"
    first, second = plan(goal, stock, 2)["steps"].itertuples()
    assert (first.reaction, second.reaction) == (_DIAZO, _WATER)
    assert second.inputs == (first.product, "[18OH2]") and second.coproducts == ("N#N",)
    assert not plan(goal, stock[:2] + ["O"], 2)["found"]
    assert not plan(goal, stock, 1)["found"]


@pytest.mark.parametrize("feeds,ion,gas", [
    (["[15NH2]c1ccccc1", "O=NO"], "N#[15N+]c1ccccc1", "N#[15N]"),
    (["Nc1ccccc1", "O=[15N]O"], "[15N]#[N+]c1ccccc1", "N#[15N]"),
    (["[15NH2]c1ccccc1", "O=[15N]O"], "[15N]#[15N+]c1ccccc1", "[15N]#[15N]"),
    (["[15NH2]c1ccccc1"], "N#[15N+]c1ccccc1", "N#[15N]"),
])
def test_restore_lost_nitrogen_labels_without_forward_expansion(feeds, ion, gas):
    water, goal = "[18OH2]", "[18OH]c1ccccc1"
    first, last = plan(goal, feeds + [water], 2)["steps"].itertuples()
    assert first.inputs == tuple(feeds) and first.product == ion
    assert last.inputs == (ion, water) and last.coproducts == (gas,)
    direct, = plan(goal, [ion, water], final_reaction=_WATER)["steps"].itertuples()
    assert direct.inputs == last.inputs and direct.coproducts == (gas,)
    assert not plan(goal, feeds + [water], 2, exclude=[_WATER])["found"]


@pytest.mark.parametrize("feed", ["Nc1ccccc1", "N#[N+]c1ccc(NC)cc1",
                                  "N#[N+]c1ccc([N+]#N)cc1", "N#[N+]c1ccc(C(=O)Cl)cc1"])
def test_hydrolysis_scope(feed):
    assert not octk.reaction_outcomes(feed, _WATER, "O")["outcomes"]


@pytest.mark.parametrize("group", ["CNC", "NCC", "N1CCNCC1"])
def test_competing_nitrosation(group):
    substrate = "Nc1ccc(" + group + ")cc1"
    goal = Chem.CanonSmiles("N#[N+]c1ccc(" + group + ")cc1")
    assert not _step((substrate,), "aniline diazotization", goal, "test")
    assert not _step((substrate, "O=NO"), _DIAZO, goal, "test")


@pytest.mark.parametrize("name", ["secondary alcohol to ketone", "PCC secondary alcohol oxidation",
                                  "hypochlorite secondary alcohol oxidation",
                                  "Jones secondary alcohol oxidation",
                                  "permanganate secondary alcohol oxidation"])
def test_protect_amine_before_oxidation(name):
    assert not _step(("CC(O)CNC",), name, "CNCC(C)=O", "test")
    product = Chem.CanonSmiles("CC(=O)CNC(C)=O")
    assert _step(("CC(O)CNC(C)=O",), name, product, "test")


@pytest.mark.parametrize("group", ["C", "c1ccc(C)cc1", "C(F)(F)F"])
def test_halide_cut_does_not_ignore_other_primary_leaving_group(group):
    arm = "CCCOS(=O)(=O)" + group
    assert not _step(("Oc1ccccc1", "Br" + arm), "phenol Williamson synthesis",
                     Chem.CanonSmiles("c1ccccc1O" + arm), "test")


@pytest.mark.parametrize("tail", ["OC", "NC", "C"])
def test_radical_template_omits_enol_path(tail):
    feed = "CC(=O)CC(=O)" + tail
    product = Chem.CanonSmiles("BrCC(=O)CC(=O)" + tail)
    assert not _step((feed,), "radical bromination", product, "test")
    assert _step((feed,), "ketone alpha bromination", product, "test")["other_products"]


def test_tertiary_formamide_and_labelled_sulfate():
    feed = "CN(C=O)Cc1ccc(O)cc1"
    sulfate = "COS(=O)(=O)O[13CH3]"
    goal = "CN(C=O)Cc1ccc(O[13CH3])cc1"
    step, = plan(goal, [feed, sulfate], final_reaction=transfer._METHYL)["steps"].itertuples()
    assert step.coproducts == ("COS(=O)(=O)O",)
    assert len(step.other_products) == 1 and step.selectivity == "unranked"
    assert Counter(v[1] for v in step.route_origins.values())[Chem.CanonSmiles(sulfate)] == 1


@pytest.mark.parametrize("group", ["C=O", "CNC", "CNC(C)=O", "CN(C)C"])
def test_phenol_competitors(group):
    assert not octk.reaction_outcomes("Oc1ccc(" + group + ")cc1", transfer._METHYL,
                                      "COS(=O)(=O)OC")["outcomes"]


def test_lactam_substitution_compares_elimination_and_warns_of_quaternization():
    donor = "CN1CCC(C[18O]S(C)(=O)=O)C1=O"
    partner = "CCN1CCNCC1"
    goal = "CN1CCC(CN2CCN(CC)CC2)C1=O"
    step, = plan(goal, [partner, donor], final_reaction=transfer._SECONDARY[0])["steps"].itertuples()
    assert step.coproducts == (Chem.CanonSmiles("C[S](=O)(=O)[18OH]"),)
    assert "quaternized" in str(step.cautions)
    assert (Chem.CanonSmiles("CN1CCC(=C)C1=O"),) in step.other_products
    assert step.selectivity == "unranked"


def test_ortho_is_not_para_toluenesulfonyl_chloride():
    name = "alcohol activation with sulfonyl chloride"
    goal = "CCCOS(=O)(=O)c1ccc(C)cc1"
    assert plan(goal, ["CCCO", "Cc1ccc(S(=O)(=O)Cl)cc1"], final_reaction=name)["found"]
    assert not plan(goal, ["CCCO", "Cc1ccccc1S(=O)(=O)Cl"], final_reaction=name)["found"]
