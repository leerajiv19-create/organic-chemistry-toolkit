"""Exact sulfonate transfer and reuse of the retained arm of an anhydride."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _cyclic_ethers


def plan(target, stock, steps=2, **opts):
    return octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
                                    first_match=True, max_steps=steps, max_nodes=30,
                                    review_competition=True, show=False, **opts)


@pytest.mark.parametrize("name,tail", list(zip(_cyclic_ethers._STEPS, ["S(C)(=O)=O", "S(=O)(=O)c2ccc(C)cc2"])))
@pytest.mark.parametrize("initial,final", [("@", "@@"), ("@@", "@")])
def test_both_hands_invert_and_keep_remote_geometry(name, tail, initial, final):
    donor = f"C[C@H]1CC[C{initial}H]([18O]{tail})C1"
    target = f"C[C@H]1CC[C{final}H](Oc2ccccc2)C1"
    result = octk.reaction_outcomes(donor, name, "Oc1ccccc1", explain=True)
    assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, (target, "[18OH]" + tail))))]
    assert not result["major_outcomes"]
    # The isotope leaves. Check the ordinary donor from the reverse cut too.
    stock = [donor.replace("[18O]", "O"), "Oc1ccccc1"]
    step, = plan(target, stock, 1, forward_depth=0)["steps"].itertuples()
    assert step.reaction == name
    assert not plan(target.replace(f"[C{final}H](O", f"[C{initial}H](O"), stock, 1)["found"]


@pytest.mark.parametrize("ring", ["C1CCCC1", "C1CCOCC1", "C1CCCCCC1"])
@pytest.mark.parametrize("chloride", ["CS(=O)(=O)Cl", "Cc1ccc(S(=O)(=O)Cl)cc1"])
def test_activation_then_displacement_with_competing_elimination(ring, chloride):
    phenol = "[18OH]c1ccc(F)cc1"
    alcohol = "O" + ring
    target = "Fc1ccc([18O]" + ring.replace("1", "2") + ")cc1"
    first, second = plan(target, [phenol, alcohol, chloride])["steps"].itertuples()
    assert first.reaction == "alcohol activation with sulfonyl chloride"
    assert Chem.CanonSmiles(chloride) in first.inputs
    assert second.reaction in _cyclic_ethers._STEPS
    assert second.selectivity == "unranked" and second.alternatives >= 1
    assert all("=" in group[0] and len(group) == 1 for group in second.other_products)
    assert {s[1] for s in second.route_origins.values()} == set(map(Chem.CanonSmiles, [phenol, alcohol]))


@pytest.mark.parametrize("ring", ["C1CC1", "C1CCC1", "C1CCCCCCC1", "C1OCCCC1", "C1C(C)CCC1",
                                  "C1CC(O)CC1", "C1CC2CCC1C2", "C1(C)CCCC1", "CC", "C1CC(Br)CC1"])
def test_no_strained_branched_or_competing_handles(ring):
    assert not octk.reaction_outcomes("CS(=O)(=O)O" + ring, _cyclic_ethers._STEPS[0],
                                      "Oc1ccccc1")["outcomes"]


@pytest.mark.parametrize("phenol", ["OCC", "Oc1ccc(O)cc1", "Oc1ccc(N)cc1", "Oc1ccc(S)cc1"])
def test_phenol_scope(phenol):
    assert not octk.reaction_outcomes("CS(=O)(=O)OC1CCCC1", _cyclic_ethers._STEPS[0], phenol)["outcomes"]


def test_recover_both_arms_of_stock_mixed_anhydride_after_diazotization():
    donor = "CCC(=O)OC(C)=O"
    feed = "Nc1ccc(F)cc1"
    for arm, other in (("CC", "C"), ("C", "CC")):
        target = arm + "C(=O)Oc1ccc(F)cc1"
        route = plan(target, [feed, donor], 3)
        assert list(route["steps"].reaction) == [
            "aniline diazotization", "diazonium hydrolysis", "phenol acylation with anhydride"]
        last = route["steps"].iloc[-1]
        assert last.coproducts == (Chem.CanonSmiles(other + "C(=O)O"),)
        assert last.alternatives == 1
        assert Counter(v[1] for v in last.route_origins.values()) == {
            Chem.CanonSmiles(feed): 6, Chem.CanonSmiles(donor): len(arm)+1}
    assert not plan("CCC(=O)Oc1ccc(F)cc1", [feed, "CC(=O)OC(C)=O"], 3)["found"]


def test_phenol_acylation_before_acid_chloride():
    route = plan("CCC(=O)Oc1ccc(C(=O)Cl)cc1",
                 ["Nc1ccc(C(=O)O)cc1", "CCC(=O)OC(=O)CC", "O=S(Cl)Cl"], 4)
    assert list(route["steps"].reaction)[-2:] == [
        "phenol acylation with anhydride", "carboxylic acid activation with thionyl chloride"]
