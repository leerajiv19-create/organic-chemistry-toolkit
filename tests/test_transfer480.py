"""General donor identity, competing reactions and label routing."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _transfer480 as t


def plan(goal, feeds, steps=1, **options):
    return octk.plan_retrosynthesis(goal, feeds, stock_only=True, carbon_stock=True,
        first_match=True, review_competition=True, strict_stereo=True, max_nodes=30,
        max_steps=steps, forward_depth=1, show=False, **options)


@pytest.mark.parametrize("chloride,i", [("CS(=O)(=O)Cl", 0), ("Cc1ccc(S(=O)(=O)Cl)cc1", 1)])
@pytest.mark.parametrize("partner,goal,rules", [
    ("[18OH]c1ccccc1", "CCC[18O]c1ccccc1", t._PHENOL),
    ("CC[15NH2]", "CCC[15NH]CC", t._AMINE),
])
def test_activation_and_exact_partner(chloride, i, partner, goal, rules):
    stock = [partner, "CCCO", chloride]
    first, second = plan(goal, stock, 2)["steps"].itertuples()
    assert first.reaction == "alcohol activation with sulfonyl chloride"
    assert second.reaction == rules[i] and first.product in second.inputs
    assert ("C=CC",) in second.other_products and second.selectivity == "unranked"
    assert set(v[1] for v in second.route_origins.values()) == set(map(Chem.CanonSmiles, stock[:2]))
    assert not plan(goal, stock, 1, final_reaction=rules[i])["found"]
    if rules == t._PHENOL:
        # The same feeds permit a distinct, direct Mitsunobu proposal.
        assert plan(goal, stock, 1)["steps"].reaction.tolist() == ["Mitsunobu ether formation with a phenol"]


def test_primary_triflate_has_distinct_oxygen_sources():
    r = octk.reaction_outcomes("Oc1ccc(F)cc1", t._PHENOL[2], "FC(F)(F)C[18O]S(=O)(=O)C(F)(F)F")
    assert r["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles,
        ("Fc1ccc(OCC(F)(F)F)cc1", "[18OH]S(=O)(=O)C(F)(F)F"))))]


@pytest.mark.parametrize("x,rule", list(zip(("Cl", "Br"), t._AMMONIA)))
def test_ammonia(x, rule):
    feed = "COc1cccc(C" + x + ")c1"
    target = "COc1cccc(C[15NH2])c1"
    step, = plan(target, [feed, "[15NH3]"])["steps"].itertuples()
    assert step.reaction == rule and step.coproducts == (x,)
    assert not plan(target, [feed, "N"])["found"]


def test_sulfate_both_methyl_groups():
    r = octk.reaction_outcomes("C[C@H](O)CC", t._METHYL, "COS(=O)(=O)O[13CH3]")
    assert set(r["outcomes"]) == {tuple(sorted(map(Chem.CanonSmiles, (ether, acid))))
                                for ether, acid in (("C[C@H](OC)CC", "[13CH3]OS(=O)(=O)O"),
                                                    ("C[C@H](O[13CH3])CC", "COS(=O)(=O)O"))}
    assert not r["major_outcomes"]


def test_imide_nitrogen_comes_from_amine():
    feeds = ["C[C@@H]([15NH2])CC", "CCOC(=O)N1C(=O)c2ccccc2C1=O"]
    target = "C[C@@H]([15N]1C(=O)c2ccccc2C1=O)CC"
    step, = plan(target, feeds)["steps"].itertuples()
    assert step.reaction == t._PHTHALOYL and step.coproducts == ("CCOC(N)=O",)
    assert Counter(v[1] for v in step.route_origins.values()) == dict(zip(map(Chem.CanonSmiles, feeds), (4, 8)))


def test_ring_chlorosulfonation_unranked():
    r = octk.reaction_outcomes("CCc1ccc(Cl)cc1", t._SULFONYL, "O=[34S](=O)(O)Cl")
    assert len(r["outcomes"]) == 2 and not r["major_outcomes"]
    assert all("O" in group and "[34S]" in "".join(group) for group in r["outcomes"])


def test_thp_cleavage_separate_from_boc_loss():
    ether = "CC(C)(C)OC(=O)N[C@H](C)C[18O]C1CCCCO1"
    goal = "CC(C)(C)OC(=O)N[C@H](C)C[18OH]"
    step, = plan(goal, [ether])["steps"].itertuples()
    assert step.reaction == t._THP and step.coproducts == ("O=CCCCCO",)
    assert "conditional" in step.conditions
    assert not octk.reaction_outcomes(ether, "THP alcohol deprotection")["outcomes"]


@pytest.mark.parametrize("tail,rule", list(zip(("C", "CC"), t._OXIME)))
def test_ketoxime_no_assigned_geometry(tail, rule):
    r = octk.reaction_outcomes("BrCC(=[18O])c1ccccc1", rule, tail + "O[15NH2]")
    goal = Chem.CanonSmiles(tail + "O[15N]=C(CBr)c1ccccc1")
    assert r["outcomes"] == [tuple(sorted((goal, "[18OH2]")))]


@pytest.mark.parametrize("name,feeds", [
    (t._THP, ["CCOC1CCCCO1"]),
    (t._THP, ["CC(C)(C)OC(=O)OCCOC1CCCCO1"]),
    (t._THP, ["CC(C)(C)OC(=O)NCC(OC1CCCCO1)COC(C)(C)C"]),
    (t._PHTHALOYL, ["CCNC", "CCOC(=O)N1C(=O)c2ccccc2C1=O"]),
    (t._PHTHALOYL, ["NCCN", "CCOC(=O)N1C(=O)c2ccccc2C1=O"]),
    (t._SULFONYL, ["Nc1ccccc1", "O=S(=O)(O)Cl"]),
    (t._SULFONYL, ["COc1ccccc1", "O=S(=O)(O)Cl"]),
    (t._SULFONYL, ["c1ccc2ccccc2c1", "O=S(=O)(O)Cl"]),
    (t._PHENOL[0], ["Oc1ccccc1", "CC(C)OS(C)(=O)=O"]),
    (t._PHENOL[0], ["Oc1ccccc1", "CC(C)(C)COS(C)(=O)=O"]),
    (t._AMINE[0], ["NCCO", "CCOS(C)(=O)=O"]),
    (t._AMMONIA[0], ["CC(Cl)c1ccccc1", "N"]),
    (t._AMMONIA[0], ["ClCc1ccccc1", "CN"]),
    (t._METHYL, ["OCCO", "COS(=O)(=O)OC"]),
    (t._METHYL, ["OCCN", "COS(=O)(=O)OC"]),
    (t._OXIME[0], ["CC=O", "CON"]),
    (t._OXIME[1], ["CC(=O)CC(C)=O", "CCON"]),
])
def test_exclusions(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]
