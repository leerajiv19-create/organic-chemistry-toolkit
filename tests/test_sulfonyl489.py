"""Explicit sulfonyl donors, site competition and conditional acid tolerance."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _sulfonyl489 as rules, _transfer480


@pytest.mark.parametrize("thiol,kind", [("CCS", "alkanethiol"), ("Sc1ccccc1", "arenethiol")])
def test_thiolate_cannot_assume_sulfonyl_chloride_survival(thiol, kind):
    name = kind + " alkylation with a primary halide"
    assert not octk.reaction_outcomes(thiol, name, "BrCCc1ccc(S(=O)(=O)Cl)cc1")["outcomes"]
    assert octk.reaction_outcomes(thiol, name, "BrCCc1ccc(S(=O)(=O)C)cc1")["outcomes"]


def _plan(goal, stock, rule):
    return octk.plan_retrosynthesis(
        goal, stock, final_reaction=rule, stock_only=True, carbon_stock=True,
        first_match=True, strict_stereo=True, review_competition=True,
        max_steps=1, max_nodes=30, forward_depth=0, show=False,
    )


@pytest.mark.parametrize("group", [
    "CS(=O)(=O)", "Cc1ccc(cc1)S(=O)(=O)", "CC[34S](=O)(=O)",
    "O=[N+]([O-])c1ccc(cc1)S(=O)(=O)",
])
def test_exact_transfer(group):
    phenol = "[18OH]c1ccc(F)cc1"
    donor = group + "Cl"
    goal = group + "[18O]c1ccc(F)cc1"
    result = octk.reaction_outcomes(phenol, rules._PHENOL, donor, explain=True)
    row, = result["ranked_outcomes"]
    assert set(row["products"]) == {Chem.CanonSmiles(goal), "Cl"}
    origins = row["why"]["changes"]["product_origins"]
    assert Counter(ref for product in origins for ref in product) == Counter(
        (slot, atom.GetIdx()) for slot, smiles in enumerate((phenol, donor))
        for atom in Chem.MolFromSmiles(smiles).GetAtoms())
    step, = _plan(goal, [phenol, donor], rules._PHENOL)["steps"].itertuples()
    assert step.check == "exact_match"
    assert not _plan(goal, [phenol, "CCCS(=O)(=O)Cl"], rules._PHENOL)["found"]


def test_diphenol_competes_without_preference():
    r = octk.reaction_outcomes("Oc1ccc(O)c(F)c1", rules._PHENOL, "CS(=O)(=O)Cl")
    assert not r["major_outcomes"]
    assert set(r["outcomes"]) == {tuple(sorted((Chem.CanonSmiles(product), "Cl"))) for product in (
        "CS(=O)(=O)Oc1ccc(O)c(F)c1", "Oc1ccc(OS(=O)(=O)C)c(F)c1")}


@pytest.mark.parametrize("arm", ["CO", "CC(=O)N"])
@pytest.mark.parametrize("spectator,count", [("", 3), ("(S(=O)(=O)CC)", 2)])
def test_conditional_ring_positions(arm, spectator, count):
    feed = arm + "c1ccc" + spectator + "cc1"
    acid = "O=[34S](=O)(O)Cl"
    goal = feed + "[34S](=O)(=O)Cl"
    r = octk.reaction_outcomes(feed, rules._RING, acid)
    assert len(r["outcomes"]) == count and not r["major_outcomes"]
    assert all("O" in group and "[34S]" in "".join(group) for group in r["outcomes"])
    step, = _plan(goal, [feed, acid], rules._RING)["steps"].itertuples()
    assert step.selectivity == "unranked" and len(step.other_products) == count - 1
    assert not octk.reaction_outcomes(feed, _transfer480._SULFONYL, acid)["outcomes"]


@pytest.mark.parametrize("feed", [
    "CCOc1ccccc1", "COc1ccc(N)cc1", "COc1ccc(O)cc1", "COc1ccc(SC)cc1",
    "COc1ccc(S(=O)C)cc1", "COc1ccc(OS(=O)(=O)C)cc1", "COc1ccc(S(=O)(=O)Cl)cc1",
    "COc1ccc(C=C)cc1", "COc1ccc(-c2ccccc2)cc1", "CS(=O)(=O)c1ccccc1",
])
def test_ring_exclusions(feed):
    assert not octk.reaction_outcomes(feed, rules._RING, "O=S(=O)(O)Cl")["outcomes"]


@pytest.mark.parametrize("feed,donor", [
    ("CCO", "CS(=O)(=O)Cl"), ("Nc1ccc(O)cc1", "CS(=O)(=O)Cl"),
    ("OCc1ccc(O)cc1", "CS(=O)(=O)Cl"), ("Oc1ccccc1", "O=S(=O)(O)Cl"),
    ("Oc1ccccc1", "COS(=O)(=O)Cl"), ("Oc1ccccc1", "ClS(=O)(=O)CCS(=O)(=O)Cl"),
    ("Oc1ccccc1", "Oc1ccc(S(=O)(=O)Cl)cc1"), ("Oc1ccccc1", "CS(=O)(=O)O"),
])
def test_transfer_exclusions(feed, donor):
    assert not octk.reaction_outcomes(feed, rules._PHENOL, donor)["outcomes"]
