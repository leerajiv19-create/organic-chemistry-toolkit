"""Exact thiazole precursors, ester identities and site-competition controls."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _THIAZOLE, _THIOAMIDE
from organic_chemistry_toolkit._ring_extensions import _AMINOTHIAZOLE
from organic_chemistry_toolkit._thiourea480 import _CLOSURES


def plan(goal, stock, **options):
    defaults = dict(forward_depth=0, stock_only=True, carbon_stock=True, strict_stereo=True,
                    first_match=True, review_competition=True, max_steps=2, max_nodes=30,
                    final_reaction="ester hydrolysis", show=False)
    return octk.plan_retrosynthesis(goal, stock, **(defaults | options))


@pytest.mark.parametrize("goal,addition,reduction", [
    ("CC[18OH]", "C=[18O]", ("NaBH4 aldehyde reduction", "CC=[18O]")),
    ("CC(C)[18OH]", "CC=[18O]", ("NaBH4 ketone reduction", "CC(C)=[18O]")),
    ("CC(C)(C)[18OH]", "CC(C)=[18O]", None),
])
def test_labelled_alcohol_recovers_neutral_carbonyl(goal, addition, reduction):
    cuts = octk.retrosynthesis(goal, return_details=True)
    exact = {(c["forward_reaction"], p) for c in cuts if c["forward_status"] == "exact_match"
             for p in c["precursors"]}
    for name in ("Grignard addition", "organolithium addition"):
        assert (name, addition) in exact
    if reduction:
        assert reduction in exact


@pytest.mark.parametrize("name,feed,product", [
    (name, "C[13CH2][18OH]", "C[13CH]=[18O]") for name in (
        "PCC primary alcohol oxidation", "hypochlorite primary alcohol oxidation",
        "primary alcohol to aldehyde")
] + [
    (name, "C[13CH](C)[18OH]", "C[13C](C)=[18O]") for name in (
        "PCC secondary alcohol oxidation", "hypochlorite secondary alcohol oxidation",
        "secondary alcohol to ketone")
] + [
    ("benzyl alcohol oxidation", "c1ccccc1[13CH2][18OH]", "[18O]=[13CH]c1ccccc1"),
    ("Jones primary alcohol oxidation", "C[13CH2][18OH]", "C[13C](O)=[18O]"),
])
def test_labelled_carbonyl_has_no_hydroxyl_hydrogen(name, feed, product):
    report = octk.reaction_outcomes(feed, name)
    assert not report["invalid_outcomes"]
    assert report["outcomes"] == [(Chem.CanonSmiles(product),)]


@pytest.mark.parametrize("name,partner,target", [
    (_THIOAMIDE, "CCC(N)=S", "CCc1nc(C)cs1"),
    (_THIAZOLE, "NC(N)=S", "Nc1nc(C)cs1"),
    (_AMINOTHIAZOLE, "CNC(N)=S", "CNc1nc(C)cs1"),
])
def test_both_precursors_are_hypotheses(name, partner, target):
    cuts = octk.retrosynthesis(target, return_details=True)
    assert {r["precursors"] for r in cuts if r["forward_reaction"] == name
            and r["forward_status"] == "exact_match"} == {
        tuple(sorted((Chem.CanonSmiles(partner), "CC(=O)C" + x))) for x in ("Cl", "Br")}
    for x in ("Cl", "Br"):
        feed = "CC(=O)C" + x
        step, = plan(target, [partner, feed], max_steps=1, final_reaction=name)["steps"].itertuples()
        assert step.inputs == (feed, Chem.CanonSmiles(partner))
    assert not plan(target, [partner, "CC(=O)CF"], max_steps=1, final_reaction=name)["found"]


@pytest.mark.parametrize("acyl", ["CC", "CCC", "CC(C)(C)C", "c1ccccc1C"])
@pytest.mark.parametrize("x", ["Cl", "Br"])
def test_keep_actual_ester_until_after_cyclization(acyl, x):
    ketone = "CC(=O)C" + x
    donor = acyl + "(=O)OCC(N)=S"
    ring, release = plan("Cc1csc(CO)n1", [donor, ketone])["steps"].itertuples()
    assert ring.reaction == _THIOAMIDE and ring.inputs == (ketone, Chem.CanonSmiles(donor))
    assert release.inputs == (ring.product,)
    assert release.coproducts == (Chem.CanonSmiles(acyl + "(=O)O"),)
    assert Counter(ref[1] for ref in release.route_origins.values()) == {
        ketone: 3, Chem.CanonSmiles(donor): 2}
    assert not plan("Cc1csc(CO)n1", [donor, ketone], max_steps=1)["found"]


@pytest.mark.parametrize("hand", ["@", "@@"])
@pytest.mark.parametrize("halide", ["[37Cl]", "[81Br]"])
def test_local_configuration_lost_and_ester_labels_separated(hand, halide):
    ketone = f"CCC(=O)[C{hand}H]({halide})C"
    ester = "CC[13C](=O)[18O]CC(N)=S"
    target = "CCc1nc(C[18OH])sc1C"
    ring, release = plan(target, [ester, ketone])["steps"].itertuples()
    assert ring.inputs == (Chem.CanonSmiles(ketone), ester)
    assert "@" not in ring.product and "[13C]" in ring.product
    assert release.coproducts == ("CC[13C](=O)O",)
    assert release.product == Chem.CanonSmiles(target)
    assert not plan(target, [ester.replace("[18O]", "O"), ketone])["found"]


@pytest.mark.parametrize("hand,other", [("@", "@@"), ("@@", "@")])
def test_protected_haloketone_must_retain_remote_configuration(hand, other):
    feed = f"CC(=O)OC[C{hand}H](C)C(=O)C[37Cl]"
    goal = f"Cc1nc([C{other}H](C)CO)cs1"
    ring, last = plan(goal, [feed, "CC(N)=S"])["steps"].itertuples()
    assert ring.inputs[0] == Chem.CanonSmiles(feed) and last.product == Chem.CanonSmiles(goal)
    assert not plan(goal, [feed.replace(hand, other), "CC(N)=S"])["found"]


@pytest.mark.parametrize("x", ["Cl", "Br"])
def test_competing_thiourea_closures_are_not_coproducts(x):
    stock = ["CC(=O)OCCC(=O)C" + x, "NC(=S)Nc1ccccc1"]
    goal = "OCCc1csc(Nc2ccccc2)n1"
    ring, last = plan(goal, stock)["steps"].itertuples()
    assert ring.reaction == _CLOSURES["N-arylaminothiazole", x]
    assert set(ring.coproducts) == {"O", x} and last.coproducts == ("CC(=O)O",)
    assert ring.selectivity == "unranked"
    rival, = ring.other_products
    assert set(rival) == {Chem.CanonSmiles("CC(=O)OCCc1csc(=N)n1-c1ccccc1"), x, "O"}


@pytest.mark.parametrize("arm", ["Cl", "Oc1ccccc1", "OC(C)=O"])
def test_activated_acyl_competitors_remain_blocked(arm):
    name = _CLOSURES["N-arylaminothiazole", "Cl"]
    report = octk.reaction_outcomes("ClCC(=O)CCC(=O)" + arm, name, "NC(=S)Nc1ccccc1", explain=True)
    assert report["blocked"] and not report["outcomes"]


@pytest.mark.parametrize("options", [dict(protection=False), dict(exclude=[_THIOAMIDE]),
                                     dict(exclude=["ester hydrolysis"])])
def test_closure_block_respects_filters(options):
    assert not plan("Cc1csc(CO)n1", ["CC(=O)CCl", "CCC(=O)OCC(N)=S"], **options)["found"]


@pytest.mark.parametrize("feed", ["CCC(=O)OCC", "CC(C)(C)C(=O)OCC", "O=C1OCCC1"])
def test_nonacetates_are_not_acetyl_deprotections(feed):
    assert not octk.reaction_outcomes(feed, "acetyl alcohol deprotection")["outcomes"]
    assert octk.reaction_outcomes("CC(=O)OCC", "acetyl alcohol deprotection")["outcomes"] == [("CCO",)]


@pytest.mark.parametrize("arene", ["COc1ccc2cc[nH]c2c1", "COc1ccc(-c2cccs2)cc1"])
@pytest.mark.parametrize("name,second", [("Friedel-Crafts acylation", "CCC(=O)Cl"),
                                        ("Friedel-Crafts acetylation", None)])
def test_six_ring_votes_cannot_demote_unscored_sites(arene, name, second):
    result = octk.reaction_outcomes(arene, name, second, explain=True)
    assert len(result["outcomes"]) > 1 and not result["major_outcomes"]
    assert all(row["label"] == "unranked" for row in result["ranked_outcomes"])
    assert "five-membered" in result["selectivity"]
    assert octk.reaction_outcomes("COc1ccccc1", name, second)["major_outcomes"]
