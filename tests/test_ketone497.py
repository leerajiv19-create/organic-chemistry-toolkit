"""Stock-guided deoxygenation, carbonyl hypotheses and exact replay."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners468 as p, _fluoride495 as f
from organic_chemistry_toolkit.route_planner import _step

CLEMMENSEN = "Clemmensen reduction"
WK = "Wolff-Kishner reduction"
BORANE = "borane carboxylic acid reduction"


def cuts(goal, reaction):
    return {row["precursors"] for row in octk.retrosynthesis(goal, return_details=True)
            if row["forward_reaction"] == reaction and row["forward_status"] == "exact_match"}


def plan(goal, stock, **overrides):
    options = dict(stock_only=True, carbon_stock=True, first_match=True,
                   review_competition=True, strict_stereo=True, max_nodes=30,
                   forward_depth=0, max_steps=1, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(options | overrides))


@pytest.mark.parametrize("name", [CLEMMENSEN, WK])
def test_sites_and_stock_are_different_questions(name):
    assert cuts("CCCCC", name) == {("CCC(=O)CC",), ("CCCC(C)=O",)}
    assert cuts("C1CCCCC1", name) == {("O=C1CCCCC1",)}
    assert not cuts("C1CC1", name)
    assert not cuts("CC(C)C", name)
    for ketone in ("CCC(=O)CC", "CCCC(C)=O"):
        step, = plan("CCCCC", [ketone], final_reaction=name)["steps"].itertuples()
        assert step.inputs == (ketone,) and step.reaction == name
        assert len(step.route_origins) == 5
    assert not plan("CCCCC", ["CCCCC=O"], final_reaction=name)["found"]


@pytest.mark.parametrize("name", [CLEMMENSEN, WK])
@pytest.mark.parametrize("right", ["CCC", "c1ccccc1"])
def test_lost_oxygen_and_surviving_isotopes(name, right):
    feed = "C[C@H](F)C[13C](=[18O])" + right
    goal = "C[C@H](F)C[13CH2]" + right
    step, = plan(goal, [feed], final_reaction=name)["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert step.product == Chem.CanonSmiles(goal)
    assert {ref[1] for ref in step.route_origins.values()} == {Chem.CanonSmiles(feed)}
    for wrong in (feed.replace("@", "@@"), feed.replace("[13C]", "C")):
        assert not plan(goal, [wrong], final_reaction=name)["found"]


@pytest.mark.parametrize("name", [CLEMMENSEN, WK])
@pytest.mark.parametrize("feed,goal", [
    ("CC(=O)CCC=O", "CCCCC=O"), ("CC(=O)CCC(C)=O", "CCCCC(C)=O"),
    ("CC(=O)CCC(=O)OC", "CCCCC(=O)OC"), ("CC(=O)CCC(=O)Cl", "CCCCC(=O)Cl"),
    ("CC(=O)C#Cc1ccccc1", "CCC#Cc1ccccc1"), ("CC(=O)C=C", "CCC=C"),
])
def test_no_selective_route_through_competing_site(name, feed, goal):
    assert not _step((feed,), name, Chem.CanonSmiles(goal), "review")


def test_compatible_acid_and_acid_sensitive_mask():
    assert plan("CCCCCC(=O)O", ["CCC(=O)CCC(=O)O"], final_reaction=CLEMMENSEN)["found"]
    feed = "CC(=O)CCC(OC)OC"
    goal = "CCCCC(OC)OC"
    assert not plan(goal, [feed], final_reaction=CLEMMENSEN)["found"]
    assert plan(goal, [feed], final_reaction=WK)["found"]


def test_prepared_ketone_needs_its_own_step():
    feed = "CCC(O)CCC"
    goal = "CCCCCC"
    options = dict(forward_depth=1, final_reaction=WK)
    assert not plan(goal, [feed], **options)["found"]
    route = plan(goal, [feed], max_steps=2, **options)
    first, last = route["steps"].itertuples()
    assert first.product == "CCCC(=O)CC" and last.inputs == (first.product,)
    assert last.reaction == WK and first.inputs == (Chem.CanonSmiles(feed),)


def test_balanced_ranking_preserves_both_acid_reductions():
    routes = plan("CCCO", ["CCC(=O)O"], first_match=False)
    assert {BORANE, "carboxylic acid reduction"} <= set(routes["steps"].reaction)


@pytest.mark.parametrize("hand", ["@", "@@"])
def test_ionic_alcohol_replay_erases_only_local_hand(hand):
    feed = f"C[C@H](F)C#C[C{hand}H]([18OH])c1ccccc1"
    goal = "C[C@H](F)C#CCc1ccccc1"
    step, = plan(goal, [feed], final_reaction=p._IONIC)["steps"].itertuples()
    assert step.coproducts == ("[18OH2]",)
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert step.selectivity == "unranked" and any("allene" in s for s in step.cautions)
    assert not plan(goal.replace("@", "@@"), [feed], final_reaction=p._IONIC)["found"]


@pytest.mark.parametrize("feed", ["CC(O)c1ccccc1", "C#CC(O)c1ccccc1", "CC#CC(O)c1ccc(O)cc1",
                                  "CC#CC(O)c1ccc(C=O)cc1", "CC#CC(O)c1ccc(N)cc1",
                                  "CC#CC(O)c1ccc(OC)cc1", "CC#CC(C)(O)c1ccccc1"])
def test_ionic_boundaries(feed):
    assert not octk.reaction_outcomes(feed, p._IONIC)["outcomes"]


def test_diaryl_alcohol_net_atoms():
    feed = "OC(c1ccccc1)c1ccc(F)cc1"
    row, = octk.reaction_outcomes(feed, p._IONIC, explain=True)["ranked_outcomes"]
    assert set(row["products"]) == {"O", Chem.CanonSmiles("Fc1ccc(Cc2ccccc2)cc1")}
    assert Counter(ref for group in row["why"]["changes"]["product_origins"] for ref in group) == Counter(
        (0, i) for i in range(Chem.MolFromSmiles(feed).GetNumAtoms()))


@pytest.mark.parametrize("amide,amine", [("CCC(=O)NC", "CN"), ("CCC(=O)N(C)C", "CNC")])
def test_aminolysis_proposes_both_arms_and_consumes_only_stock(amide, amine):
    name = "ester aminolysis"
    for ester, alcohol in (("CCC(=O)OC", "CO"), ("CCOC(=O)CC", "CCO")):
        assert tuple(sorted((ester, amine))) in cuts(amide, name)
        step, = plan(amide, [ester, amine], final_reaction=name)["steps"].itertuples()
        assert step.inputs == (ester, amine)
        # This legacy template reports the amide only. Verify the leaving
        # alcohol in the independent electron ledger, where it is explicit.
        path = octk.generate_mechanism(ester, "acyl chloride + nucleophile",
                                       second=amine, show=False)["steps"]
        assert Chem.CanonSmiles(path.iloc[-1].after) == Chem.CanonSmiles(amide + "." + alcohol)
    assert not plan(amide, [amine], final_reaction=name)["found"]


def test_retained_carbamate_and_borane_oxygen():
    target = "OCCNC(=O)OC(C)(C)C"
    assert cuts(target, f._REDUCE) == {(arm + "OC(=O)CNC(=O)OC(C)(C)C",) for arm in ("C", "CC")}
    feed = "CC[13C](=[18O])[17OH]"
    goal = "CC[13CH2][18OH]"
    step, = plan(goal, [feed], final_reaction=BORANE)["steps"].itertuples()
    assert step.inputs == (Chem.CanonSmiles(feed),)
    assert not plan(goal.replace("18", "17"), [feed], final_reaction=BORANE)["found"]
    assert not octk.reaction_outcomes("COC(=O)O", BORANE)["outcomes"]
    assert not plan("C=CCO", ["C=CC(=O)O"], final_reaction=BORANE)["found"]
