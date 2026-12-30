"""Distinguish transfer at sulfur from substitution at primary carbon."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _sulfonyl491 as s, _transfer480 as t


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def plan(target, stock, depth, **kw):
    return octk.plan_retrosynthesis(
        target, stock, max_steps=depth, max_nodes=30, forward_depth=1, stock_only=True,
        strict_stereo=True, carbon_stock=True, review_competition=True,
        first_match=True, show=False, **kw)


@pytest.mark.parametrize("name,feeds,expected", [
    (name, feeds, expected) for name, *_, feeds, expected in (*s._families(), *t._families())
    if name in (*s._STEPS, *t._SECONDARY)])
def test_reverse_and_full_origin_inventory(name, feeds, expected):
    result = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)
    assert not result["major_outcomes"] and group(*expected) in result["outcomes"]
    for row in result["ranked_outcomes"]:
        assert Counter(ref for g in row["why"]["changes"]["product_origins"] for ref in g) == Counter(
            (i, j) for i, x in enumerate(feeds) for j in range(Chem.MolFromSmiles(x).GetNumAtoms()))
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and tuple(sorted(c["precursors"])) == group(*feeds)
               for c in octk.retrosynthesis(expected[0], return_details=True))


def test_phenolic_oxygen_and_both_anhydride_arms():
    donor = "FC(F)(F)[34S](=O)(=O)[17O]" + s._TF
    ring = "C[C@H](F)c1ccc([18OH])cc1"
    result = octk.reaction_outcomes(ring, s._TRIFLATE, donor)
    arms = (s._TF, "[34S](=O)(=O)C(F)(F)F")
    assert set(result["outcomes"]) == {
        group("C[C@H](F)c1ccc([18O]" + kept + ")cc1", "[17OH]" + lost)
        for kept, lost in zip(arms, reversed(arms))}


def test_two_phenols_traced_without_claiming_preference():
    feed = "Oc1ccc(F)cc1O"
    target = "Oc1ccc(F)cc1O" + s._TF
    step, = plan(target, [feed, s._ANHYDRIDE], 1)["steps"].itertuples()
    assert step.reaction == s._TRIFLATE and step.selectivity == "unranked"
    assert step.other_products == (group("Fc1ccc(O" + s._TF + ")c(O)c1", "O" + s._TF),)
    assert Counter(x[1] for x in step.route_origins.values()) == {
        Chem.CanonSmiles(feed): 6, Chem.CanonSmiles(s._ANHYDRIDE): 1}
    assert not plan(target, [feed], 1)["found"]


@pytest.mark.parametrize("other", ["N", "OCCO", "S", "C(C)=O", "S(=O)C", "S(=O)(=O)Cl", "CBr"])
def test_triflation_competition(other):
    assert not octk.reaction_outcomes("Oc1ccc(" + other + ")cc1", s._TRIFLATE, s._ANHYDRIDE)["outcomes"]


@pytest.mark.parametrize("donor", ["CS(=O)(=O)Cl", "FS(=O)(=O)C(F)(F)F",
                                   "CS(=O)(=O)O" + s._TF, "O" + s._TF, "CC(=O)OC(C)=O"])
def test_exact_anhydride(donor):
    assert not octk.reaction_outcomes("Oc1ccccc1", s._TRIFLATE, donor)["outcomes"]


@pytest.mark.parametrize("pyrrole", ["Cn1cccc1", "c1cc[nH]n1", "c1ccc2[nH]ccc2c1",
                                     "Oc1cc[nH]c1", "NCc1cc[nH]c1", "c1cc[nH]c1-c1cc[nH]c1"])
def test_nonfused_pyrrole_scope(pyrrole):
    assert not octk.reaction_outcomes("CS(=O)(=O)Cl", s._PYRROLE, pyrrole)["outcomes"]


def test_heteroaryl_donor_preserves_bromide_and_nitrogen_label():
    result = octk.reaction_outcomes("Brc1ccsc1[34S](=O)(=O)Cl", s._PYRROLE, "c1cc[15nH]c1")
    assert result["outcomes"] == [group("Brc1ccsc1[34S](=O)(=O)[15n]1cccc1", "Cl")]


def test_pyrrole_then_acetylation_compares_alpha_and_beta():
    stock = ["CCS(=O)(=O)Cl", "c1cc[nH]c1", "CC(=O)OC(C)=O"]
    first, second = plan("CC(=O)c1cccn1S(=O)(=O)CC", stock, 2)["steps"].itertuples()
    assert first.reaction == s._PYRROLE and second.reaction == s._ACETYL
    assert first.product in second.inputs and second.selectivity == "unranked"
    assert second.other_products == (group("CC(=O)c1ccn(S(=O)(=O)CC)c1", "CC(=O)O"),)
    assert Counter(x[1] for x in second.route_origins.values()) == {
        Chem.CanonSmiles(feed): n for feed, n in zip(stock, (2, 4, 2))}


def test_labelled_anhydride_distinguishes_two_arms_at_each_position():
    result = octk.reaction_outcomes("CS(=O)(=O)n1cccc1", s._ACETYL, "C[13C](=O)[18O]C(C)=O")
    assert set(result["outcomes"]) == {
        group(kept + ring, lost + "[18OH]")
        for kept, lost in (("CC(=O)", "C[13C](=O)"), ("C[13C](=O)", "CC(=O)"))
        for ring in ("c1cccn1S(C)(=O)=O", "c1ccn(S(C)(=O)=O)c1")}


@pytest.mark.parametrize("ring", ["c1cc[nH]c1", "CS(=O)(=O)n1ccnc1", "CS(=O)(=O)n1ccc2ccccc21",
                                  "CS(=O)(=O)n1ccc(C=O)c1", "Cn1cccc1"])
def test_acetylation_requires_protected_pyrrole(ring):
    assert not octk.reaction_outcomes(ring, s._ACETYL, "CC(=O)OC(C)=O")["outcomes"]


@pytest.mark.parametrize("i", [0, 1])
def test_amine_substitution_releases_the_original_oxygen_and_compares_elimination(i):
    arm = ("S(C)(=O)=O", "S(=O)(=O)c1ccc(C)cc1")[i]
    donor = "CCC[18O]" + arm
    assert octk.reaction_outcomes("CNC", t._SECONDARY[i], donor)["outcomes"] == [
        group("CCCN(C)C", "[18OH]" + arm)]
    step, = plan("CCCN(C)C", ["CNC", "CCCO" + arm], 1, final_reaction=t._SECONDARY[i])["steps"].itertuples()
    assert ("C=CC",) in step.other_products and step.selectivity == "unranked"


@pytest.mark.parametrize("i,chloride", [(0, "CS(=O)(=O)Cl"), (1, "Cc1ccc(S(=O)(=O)Cl)cc1")])
def test_secondary_amine_requires_a_separate_activation(i, chloride):
    stock = ["N1CCCC1", "CCCO", chloride]
    target = "CCCN1CCCC1"
    rule = t._SECONDARY[i]
    activation, capture = plan(target, stock, 2, final_reaction=rule)["steps"].itertuples()
    assert activation.reaction == "alcohol activation with sulfonyl chloride"
    assert activation.product == capture.inputs[1] and ("C=CC",) in capture.other_products
    assert Counter(ref[1] for ref in capture.route_origins.values()) == {
        Chem.CanonSmiles(stock[0]): 4, "CCCO": 3}
    assert not plan(target, stock, 1, final_reaction=rule)["found"]


@pytest.mark.parametrize("amine", ["CN", "CN(C)C", "NCCNC", "OCCNC", "CC(=O)NC", "CNc1ccccc1"])
def test_secondary_amine_scope(amine):
    assert not octk.reaction_outcomes(amine, t._SECONDARY[0], "CCOS(C)(=O)=O")["outcomes"]
