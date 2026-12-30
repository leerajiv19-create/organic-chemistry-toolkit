"""Pyrazole orientation, isotope routing and explicit carbon stock."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _azine_routes, _nitrogen_assembly, _pyrazoles479 as rules


def plan(target, feeds, depth=1):
    return octk.plan_retrosynthesis(target, feeds, stock_only=True, carbon_stock=True,
                                    first_match=True, max_steps=depth, max_nodes=30, show=False)


@pytest.mark.parametrize("name,center,ring", [
    (rules._DIKETONE, "[13CH2]", "[13cH]"),
    (rules._C4, "[13CH](C)", "[13c](C)"),
])
def test_unsymmetrical_diketone(name, center, ring):
    diketone = f"CC(=[18O]){center}C(=O)CC"
    hydrazine = "[15NH2]Nc1ccccn1"
    result = octk.reaction_outcomes(diketone, name, hydrazine)
    targets = {Chem.CanonSmiles(f"Cc1{ring}c(CC){nn}1") for nn in
               ("n(-c2ccccn2)[15n]", "[15n]n(-c2ccccn2)")}
    assert set(result["outcomes"]) == {tuple(sorted((t, "O", "[18OH2]"))) for t in targets}
    assert not result["major_outcomes"]
    # Reverse cuts cannot infer an isotope on a lost oxygen.
    feeds = [diketone.replace("[18O]", "O"), hydrazine]
    for goal in targets:
        assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
                   and sorted(cut["precursors"]) == sorted(map(Chem.CanonSmiles, feeds))
                   for cut in octk.retrosynthesis(goal, return_details=True))
        step, = plan(goal, feeds)["steps"].itertuples()
        assert step.reaction == name and step.selectivity == "unranked"
        other, = targets - {goal}
        assert list(step.other_products) == [tuple(sorted((other, "O", "O")))]
    assert not plan(goal, [feeds[0], "NNc1ccccn1"])["found"]
    assert not plan(goal, [feeds[0], "[15NH2]Nc1cccnc1"])["found"]


@pytest.mark.parametrize("partner,substituent", [
    ("NNc1ccccc1", "c2ccccc2"), ("NNC", "C"),
    ("NNc1ccc([N+](=O)[O-])cc1", "c2ccc([N+](=O)[O-])cc2"),
])
def test_symmetric_ends_coalesce(partner, substituent):
    result = octk.reaction_outcomes("CC(=O)CC(C)=O", rules._DIKETONE, partner)
    target = Chem.CanonSmiles(f"Cc1cc(C)n(-{substituent})n1")
    assert result["outcomes"] == [(target, "O", "O")]


@pytest.mark.parametrize("diketone,partner", [
    ("CC(=O)C(C)(C)C(C)=O", "NNC"),
    ("CC(=O)C(C#N)C(C)=O", "NNC"),
    ("CC(=O)CC(=O)OC", "NNC"),
    ("CC(=O)CC=O", "NNC"),
    ("O=C1CC(=O)CCC1", "NNC"),
    ("CC(=O)CC(C)=O", "NN"),
    ("CC(=O)CC(C)=O", "CNNC"),
    ("CC(=O)CC(C)=O", "NN(C)C"),
    ("CC(=O)CC(C)=O", "NNC(C)=O"),
    ("CC(=O)CC(C)=O", "NNc1ccc(C=O)cc1"),
])
def test_outside_scope(diketone, partner):
    for name in rules._STEPS:
        assert not octk.reaction_outcomes(diketone, name, partner)["outcomes"]


@pytest.mark.parametrize("closure,nn", [
    (_azine_routes._CLOSURES[2], "n(-c3ccccn3)n"),
    (_azine_routes._CLOSURES[3], "nn(-c3ccccn3)"),
])
def test_dmf_acetal_to_both_pyrazoles(closure, nn):
    feeds = ["CC(=O)c1ccccc1", "CO[13CH](OC)N(C)C", "NNc1ccccn1"]
    goal = Chem.CanonSmiles(f"c1ccc(-c2c[13cH]{nn}2)cc1")
    first, last = plan(goal, feeds, 2)["steps"].itertuples()
    assert (first.reaction, last.reaction) == (_nitrogen_assembly._ENAMINONE, closure)
    assert first.coproducts == ("CO", "CO") and last.coproducts == ("CNC", "O")
    assert Counter(v[1] for v in last.route_origins.values()) == dict(
        zip(map(Chem.CanonSmiles, feeds), (8, 1, 5)))
    assert not plan(goal, feeds)["found"]
    assert not plan(goal, [feeds[0], "CN(C)[13CH]=O", feeds[2]], 2)["found"]
