"""Prefer monoacylation with an existing Boc mask still in place."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


BOC = "CC(C)(C)OC(=O)"
DONOR = "C[13CH2]C(=O)Cl"
ACYLATE = "acid chloride aminolysis"
RELEASE = "Boc deprotection"
CHIRAL = BOC + "N[C@H](C)CN"
GOAL = "N[C@H](C)CNC(=O)[13CH2]C"


def _plan(goal, stock, **options):
    settings = dict(max_steps=2, max_nodes=30, forward_depth=1, first_match=True,
                    carbon_stock=True, stock_only=True, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(settings | options))


@pytest.mark.parametrize("search", ["guided", "hybrid"])
@pytest.mark.parametrize("masked,goal", [
    (BOC + "NCCCN", "NCCCNC(=O)[13CH2]C"),
    (BOC + "N1CCNCC1", "N1CCN(C(=O)[13CH2]C)CC1"),
    (CHIRAL, GOAL),
])
def test_first_match_keeps_boc_through_aminolysis(search, masked, goal):
    plan = _plan(goal, [masked, DONOR], search=search)
    assert plan["found"]
    first, last = plan["steps"].itertuples()
    assert [first.reaction, last.reaction] == [ACYLATE, RELEASE]
    assert set(first.inputs) == {Chem.CanonSmiles(masked), Chem.CanonSmiles(DONOR)}
    assert first.product == Chem.CanonSmiles(BOC + goal)
    assert last.inputs == (first.product,)
    assert last.product == Chem.CanonSmiles(goal)
    assert first.check == last.check == "exact_match"


@pytest.mark.parametrize("options", [
    dict(max_steps=1), dict(exclude=[ACYLATE]), dict(exclude=[RELEASE]),
])
def test_retained_mask_requires_both_steps(options):
    assert not _plan(GOAL, [CHIRAL, DONOR], **options)["found"]


@pytest.mark.parametrize("stock", [
    [CHIRAL, "CCC(=O)Cl"],
    [BOC + "N[C@@H](C)CN", DONOR],
    [BOC + "NC(C)CN", DONOR],
])
def test_retained_mask_requires_exact_stock(stock):
    assert not _plan(GOAL, stock)["found"]


def test_equivalent_free_amines_can_still_give_a_monoamide():
    # Equivalent ends give the same monoamide; this does not rule out bisacylation.
    goal = "NCCCNC(=O)[13CH2]C"
    outcomes = octk.reaction_outcomes(DONOR, ACYLATE, "NCCCN")["outcomes"]
    assert (Chem.CanonSmiles(goal),) in outcomes


@pytest.mark.parametrize("feed", ["CN", "C[15NH]CC", "N1CCCC1"])
def test_cbz_release_round_trip(feed):
    masked, = octk.reaction_outcomes(feed, "Cbz amine protection")["outcomes"][0]
    assert octk.reaction_outcomes(masked, "Cbz amine deprotection")["outcomes"] == [(Chem.CanonSmiles(feed),)]


@pytest.mark.parametrize("feed", ["CN(C)C", "C[NH2+]C", "CNC(=O)C", "CNS(=O)(=O)C"])
def test_cbz_does_not_capture_unavailable_nitrogen(feed):
    assert not octk.reaction_outcomes(feed, "Cbz amine protection")["outcomes"]


def test_retain_cbz_through_reduction_and_amination():
    feeds = ["CNC", "CCOC(=O)C1CC(=O)CCN1C(=O)OCc1ccccc1", "OCCO"]
    goal = "CN(C)CC1CC2(CCN1)OCCO2"
    steps = _plan(goal, feeds, max_steps=4)["steps"]
    assert steps.reaction.tolist() == [
        "explicit vicinal diol ketone protection", "DIBAL-H ester reduction",
        "secondary amine reductive amination", "Cbz amine deprotection"]
    assert sum(v[1] == "OCCO" for v in steps.iloc[-1].route_origins.values()) == 2
    assert not _plan(goal, feeds[:-1], max_steps=4)["found"]


BOC2O = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"
TRANSFER = "explicit Boc2O amine protection"
ALKYLATE = "Boc carbamate N-alkylation"


@pytest.mark.parametrize("halide", ["Cl", "Br", "I"])
def test_carbamate_coupling_requires_both_real_donors(halide):
    feeds = [BOC2O, "NCC[C@H](C)CC", "C[13CH2]" + halide]
    goal = BOC + "N([13CH2]C)CC[C@H](C)CC"
    result = _plan(goal, feeds)
    assert result["steps"].reaction.tolist() == [TRANSFER, ALKYLATE]
    first, last = result["steps"].itertuples()
    assert set(first.coproducts) == {"CC(C)(C)O", "O=C=O"}
    assert sum(v[1] == Chem.CanonSmiles(BOC2O) for v in last.route_origins.values()) == 5
    assert Chem.CanonSmiles(feeds[2]) in last.inputs
    assert not _plan(goal, feeds[1:])["found"]
    assert not _plan(goal, [*feeds[:2], "CCBr"])["found"]


@pytest.mark.parametrize("amine,partner", [
    ("NCC", "CI"), (BOC + "N(C)C", "CI"), (BOC + "NCCO", "CI"),
    (BOC + "NCCN", "CI"), (BOC + "NCC", "CC(Br)C"), (BOC + "NCC", "BrCCBr"),
    (BOC + "NCC", "BrCC(C)(C)C"), (BOC + "NCC", "BrCC(=O)Cl"),
    (BOC + "NCC", "CN(C)CCBr"), (BOC + "NCC", "O=CCCBr"),
])
def test_carbamate_scope(amine, partner):
    assert not octk.reaction_outcomes(amine, ALKYLATE, partner)["outcomes"]


def test_boc_carbonyl_label_can_leave_as_carbon_dioxide():
    donor = BOC2O.replace("OC(=O)", "O[13C](=O)", 1)
    result = octk.reaction_outcomes("CCN", TRANSFER, donor, max_outcomes=3)
    assert not result["hit_match_cap"] and not result["major_outcomes"]
    assert set(result["outcomes"]) == {
        ("CC(C)(C)O", "CCNC(=O)OC(C)(C)C", "O=[13C]=O"),
        ("CC(C)(C)O", "CCN[13C](=O)OC(C)(C)C", "O=C=O"),
    }
