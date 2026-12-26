"""Independent checks on transferred atoms, site alternatives and stock identity."""
from collections import Counter

from rdkit import Chem
import pytest

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _nitrogen469 as n, _snar469
from organic_chemistry_toolkit.route_planner import _step
from organic_chemistry_toolkit._frontier import _priority_function


@pytest.mark.parametrize("rule,inputs,products", [
    (n._CYANO, ("C[15NH]CC", "Br[13C]#[15N]"), ("C[15N](CC)[13C]#[15N]", "Br")),
    (n._HYDROXY[0], ("CN(C)[13C]#[15N]", "N[18OH]"), ("CN(C)[13C](=[15NH])N[18OH]",)),
    (n._HYDROXY[1], ("CN(C)[13C]#[15N]", "N[18OH]"), ("CN(C)[13C]([15NH2])=N[18OH]",)),
    (n._INDOLINE[0], ("Fc1ccc2[nH][13cH]cc2c1",), ("Fc1ccc2N[13CH2]Cc2c1",)),
    (n._INDOLINE[1], ("C[C@H](F)[13c]1c[nH]c2ccccc12",), ("C[C@H](F)[13CH]1CNc2ccccc21",)),
    (n._UREA, ("C[C@@H](F)CNc1ccccc1", "C[15N]=[13C]=O"),
     ("C[C@@H](F)CN(c1ccccc1)[13C](=O)[15NH]C",)),
    (n._OXAZOLINE, ("CC[13C](=[18O])Cl", "N[13CH2]CBr"), ("CC[13C]1=N[13CH2]C[18O]1", "Cl", "Br")),
    (n._GLYCOL, ("Clc1ncccn1", "OCCO"), ("OCCOc1ncccn1", "Cl")),
    (n._BENZYL, ("O=Cc1cccc2[nH]ccc12", "Br[13CH2]c1ccc(F)cc1"),
     ("O=Cc1cccc2n([13CH2]c3ccc(F)cc3)ccc12", "Br")),
])
def test_transfer(rule, inputs, products):
    result = octk.reaction_outcomes(inputs[0], rule, *inputs[1:], explain=True)
    assert not result["invalid_outcomes"] and not result["major_outcomes"]
    assert list(map(Counter, result["outcomes"])) == [Counter(map(Chem.CanonSmiles, products))]
    assert any(v["forward_reaction"] == rule and v["forward_status"] == "exact_match"
               and Counter(v["precursors"]) == Counter(map(Chem.CanonSmiles, inputs))
               for v in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("rule,inputs", [
    (n._DIAMINE, ("Clc1ccccc1", "N1CCNCC1")),
    (n._GLYCOL, ("Clc1ccccn1", "OCCCO")),
    (n._CYANO, ("CN(C)CCNC", "BrC#N")),
    (n._CYANO, ("CNC", "C#N")),
    (n._HYDROXY[0], ("CC#N", "NO")),
    (n._INDOLINE[0], ("O=Cc1ccc2[nH]ccc2c1",)),
    (n._UREA, ("CCNC(C)=O", "CN=C=O")),
    (n._OXAZOLINE, ("CC(=O)Cl", "NCCCl")),
    (n._BENZYL, ("O=Cc1c[nH]c2ccccc12", "BrCc1ccccc1")),
])
def test_scope(rule, inputs):
    assert not octk.reaction_outcomes(inputs[0], rule, *inputs[1:])["outcomes"]


def test_piperazine_distinct_sites_keep_remote_stereo():
    r = octk.reaction_outcomes("Clc1ccccn1", n._DIAMINE, "C[C@H]1CNCCN1")
    assert not r["major_outcomes"]
    assert {tuple(sorted(group)) for group in r["outcomes"]} == {
        tuple(sorted(("Cl", Chem.CanonSmiles(s)))) for s in
        ("C[C@H]1CN(c2ccccn2)CCN1", "C[C@H]1CNCCN1c1ccccn1")}


def test_both_diamine_nitrogens_remain_visible():
    inputs = ("N#Cc1ccc(F)cc1", "NC1CCNC1")
    goals = ("N#Cc1ccc(NC2CCNC2)cc1", "N#Cc1ccc(N2CCC(N)C2)cc1")
    for rule, goal, rival in zip(_snar469._ARYL[:2], goals, reversed(goals)):
        step = _step(inputs, rule, Chem.CanonSmiles(goal), "")
        assert step["selectivity"] == "unranked"
        assert Counter(step["other_products"][0]) == Counter(("F", Chem.CanonSmiles(rival)))


def test_carbon_must_come_from_the_labelled_donor():
    for donor, expected in (("Br[13C]#N", True), ("BrC#N", False), ("[13CH]#N", False)):
        plan = octk.plan_retrosynthesis("CCN(CC)[13C](=N)NO", ["CCNCC", donor, "NO"],
            max_steps=2, max_nodes=30, first_match=True, stock_only=True, carbon_stock=True, show=False)
        assert bool(plan["found"]) == expected
        if expected:
            assert plan["steps"].reaction.tolist() == [n._CYANO, n._HYDROXY[0]]
            assert ("starting material", Chem.CanonSmiles(donor), 1) in plan["steps"].iloc[-1].route_origins.values()


@pytest.mark.parametrize("feed,intermediate,goal", [
    ("CC(=O)O", "CC(=O)Cl", "CC(=O)NC[C@H](C)F"),
    ("CCO", "CCBr", "CCNC[C@H](C)F"),
])
def test_prepared_electrophile_requires_intact_stock_partner_and_budget(feed, intermediate, goal):
    def rank(partner, limit=3, precursor=feed):
        stock = {feed, Chem.CanonSmiles(partner)}
        incoming = {intermediate: [((precursor,), "preparation")]}
        key = _priority_function("guided", stock, incoming, max_steps=limit)
        return key([], {goal, "CCl"})
    match = "NC[C@H](C)F"
    assert rank(match) < rank(match, limit=2)
    assert rank(match) < rank("NC[C@@H](C)F")
    assert rank(match) < rank("[15NH2]C[C@H](C)F")
    assert rank(match) < rank(match, precursor="CO")


def test_azole_arylation_keeps_alternative_nitrogen():
    from organic_chemistry_toolkit import _aromatic469 as a
    feeds = ("Brc1ccccc1", "Cc1cc[nH]n1")
    step = _step(feeds, a._ARYL[0], Chem.CanonSmiles("c1ccccc1-n1ccc(C)n1"), "")
    assert step["selectivity"] == "unranked"
    assert Counter(step["other_products"][0]) == Counter(("Br", Chem.CanonSmiles("c1ccccc1-n1nccc1C")))
