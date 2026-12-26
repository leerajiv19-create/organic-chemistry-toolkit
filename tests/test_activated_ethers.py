"""Exact donor, activation, atom and competing-site checks for two SNAr rules."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._azine_routes import _FLUORO_ETHER, _SULFONE


def plan(target, stock, rx):
    return octk.plan_retrosynthesis(target, stock, max_steps=1, max_nodes=30, forward_depth=0,
                                    carbon_stock=True, first_match=True, final_reaction=rx, show=False)


@pytest.mark.parametrize("rx,source,ring,leaving", [
    (_FLUORO_ETHER, "Fc1ccccc1C#N", "c2ccccc2C#N", "F"),
    (_FLUORO_ETHER, "Fc1ccc([N+](=O)[O-])cc1", "c2ccc([N+](=O)[O-])cc2", "F"),
    (_FLUORO_ETHER, "Fc1ccc(C=O)cc1", "c2ccc(C=O)cc2", "F"),
    (_SULFONE, "CS(=O)(=O)c1ncccn1", "c2ncccn2", "CS(=O)O"),
    (_SULFONE, "CS(=O)(=O)c1ccncc1", "c2ccncc2", "CS(=O)O"),
])
def test_oxygen_transfer_and_exact_reverse(rx, source, ring, leaving):
    phenol = "C[C@H](C#N)c1ccc([18OH])cc1"
    target = Chem.CanonSmiles("C[C@H](C#N)c1ccc([18O]" + ring + ")cc1")
    report = octk.reaction_outcomes(source, rx, phenol, explain=True)
    assert report["outcomes"] == [tuple(sorted((target, Chem.CanonSmiles(leaving))))]
    assert not report["invalid_outcomes"] and not report["major_outcomes"]
    refs = report["ranked_outcomes"][0]["why"]["changes"]["product_origins"]
    assert Counter(ref for group in refs for ref in group) == Counter(
        (slot, i) for slot, s in enumerate((source, phenol))
        for i in range(Chem.MolFromSmiles(s).GetNumAtoms()))
    step, = plan(target, [source, phenol], rx)["steps"].itertuples()
    assert step.forward_product == target and step.coproducts == (Chem.CanonSmiles(leaving),)
    assert not plan(target, [source, phenol.replace("[18OH]", "O")], rx)["found"]


def test_two_activated_fluorides_keep_both_ether_sites_and_hf():
    stock = ["O=Cc1ccc(F)cc1F", "Oc1cccnc1"]
    result = octk.reaction_outcomes(stock[0], _FLUORO_ETHER, stock[1])
    targets = [Chem.CanonSmiles(s) for s in ("O=Cc1ccc(Oc2cccnc2)cc1F", "O=Cc1ccc(F)cc1Oc1cccnc1")]
    assert set(result["outcomes"]) == {tuple(sorted(("F", s))) for s in targets}
    assert not result["major_outcomes"]
    for target in targets:
        step, = plan(target, stock, _FLUORO_ETHER)["steps"].itertuples()
        assert step.alternatives == 1 and step.selectivity == "unranked"


def test_mask_carbon_leaves_and_ester_survives():
    feed = "[13CH3]S(=O)(=O)c1nccc(C(=O)OCC)n1"
    report = octk.reaction_outcomes(feed, _SULFONE, "Oc1ccc(C)cc1")
    assert report["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, (
        "[13CH3]S(=O)O", "Cc1ccc(Oc2nccc(C(=O)OCC)n2)cc1"))))]


@pytest.mark.parametrize("source", ["Fc1ccccc1", "Fc1cccc(C=O)c1", "Fc1ccc(CC#N)cc1",
                                    "Clc1ccc(C#N)cc1", "O=Cc1ccc(F)cc1Cl"])
def test_fluorine_requires_same_ring_activation_without_competing_halide(source):
    assert not octk.reaction_outcomes(source, _FLUORO_ETHER, "Oc1ccccc1")["outcomes"]


@pytest.mark.parametrize("source", ["CS(=O)(=O)c1cccnc1", "CS(=O)(=O)c1ccccc1",
                                    "CSc1ccncc1", "CS(=O)c1ccncc1", "CS(=O)(=O)c1nccnc1Cl"])
def test_azine_requires_methylsulfone_and_uncontested_activation(source):
    assert not octk.reaction_outcomes(source, _SULFONE, "Oc1ccccc1")["outcomes"]


@pytest.mark.parametrize("donor", ["Oc1ccccn1", "Oc1ccncc1", "Oc1ccc(N)cc1", "Oc1ccc(S)cc1",
                                   "Oc1ccc(O)cc1", "Oc1ccccc1.C", "CCO", "[Na+].[O-]c1ccccc1"])
def test_donor_competition_and_exact_form(donor):
    for name, source in ((_FLUORO_ETHER, "Fc1ccc(C#N)cc1"), (_SULFONE, "CS(=O)(=O)c1ccncc1")):
        assert not octk.reaction_outcomes(source, name, donor)["outcomes"]
