"""Competition for a single aromatic C-bromination, independent of route targets."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


RULE = "aromatic bromination"


@pytest.mark.parametrize("side,aryl", [
    ("CC", "c2cccc(C)c2"), ("C1CCCCC1", "c2cccc(F)c2"),
    ("CC[C@H](C)", "c2cccc(Cl)c2"),
])
def test_amino_donation_vs_benzenoid_votes(side, aryl):
    mol = Chem.MolFromSmiles(f"{side}c1[13cH]c(N)n(-{aryl})n1")
    expected = (Chem.CanonSmiles(f"{side}c1[13c](Br)c(N)n(-{aryl})n1"),)
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        result = octk.reaction_outcomes(substrate, RULE, explain=True)
        assert len(result["outcomes"]) == 5
        assert result["major_outcomes"] == [expected]
        assert octk.reaction_outcomes(substrate, RULE, major_only=True)["outcomes"] == [expected]
        changes = result["ranked_outcomes"][0]["why"]["changes"]
        assert substrate.GetAtomWithIdx(changes["template_sites"][1][1]).GetIsotope() == 13


@pytest.mark.parametrize("substrate,product", [
    ("c1ccoc1", "Brc1ccco1"),
    ("Cn1cccc1", "Cn1c(Br)ccc1"),
    ("Clc1ccc(-c2cccs2)cc1", "Clc1ccc(-c2ccc(Br)s2)cc1"),
    ("c1ccc(-c2ccc[nH]2)cc1", "c1ccc(-c2ccc(Br)[nH]2)cc1"),
    ("Nc1ccnn1-c1ccccc1", "Nc1c(Br)cnn1-c1ccccc1"),
])
def test_simple_donor_ring_sites(substrate, product):
    result = octk.reaction_outcomes(substrate, RULE)
    assert len(result["outcomes"]) > 1
    assert result["major_outcomes"] == [(Chem.CanonSmiles(product),)]


@pytest.mark.parametrize("substrate", [
    "Cc1cc(N)n(-c2ccc(OC)cc2)n1",  # competing donor
    "O=C(O)c1cc(N)n(-c2ccc(Cl)cc2)n1",  # withdrawing group
    "Cc1cc(N)n(-c2cc(C)cc(C)c2)n1",
    "Cc1ccnn1-c1cccc(F)c1",  # no amino donor
    "Cc1ccc(-c2ccoc2)cc1",  # inequivalent alpha sites
    "Cc1ccc2[nH]ccc2c1",  # fused system
    "Cc1ccc(-c2ccc(-c3ccco3)s2)cc1",  # two donor rings
    "Cc1cc([NH3+])n(-c2ccc(Cl)cc2)n1",
])
def test_no_cross_ring_preference_from_arene_votes_alone(substrate):
    result = octk.reaction_outcomes(substrate, RULE, major_only=True)
    assert len(result["outcomes"]) > 1
    assert not result["major_outcomes"]
    assert {row["label"] for row in result["ranked_outcomes"]} == {"unranked"}


def test_partial_enumeration_cannot_assign_preference():
    result = octk.reaction_outcomes("Cc1cc(N)n(-c2cccc(Cl)c2)n1", RULE, max_outcomes=2)
    assert result["hit_match_cap"] and not result["major_outcomes"]


def test_reagent_prediction_distinguishes_favored_from_minor_evidence():
    simple = octk.predict_reaction("Cc1cc(N)n(-c2cccc(F)c2)n1", "Br2/FeBr3")
    assert len(simple["candidates"]) == 5
    assert simple["favored_groups"] == [(Chem.CanonSmiles("Cc1c(Br)c(N)n(-c2cccc(F)c2)n1"),)]
    assert not simple["minor_groups"]
    competing = octk.predict_reaction("Cc1cc(N)n(-c2ccc(OC)cc2)n1", "Br2/FeBr3")
    assert len(competing["candidates"]) == 3
    assert not competing["favored_groups"] and not competing["minor_groups"]


def test_ordinary_arene_and_other_reaction_controls():
    assert set(octk.reaction_outcomes("Cc1ccccc1", RULE)["major_outcomes"]) == {
        ("Cc1ccc(Br)cc1",), ("Cc1ccccc1Br",)}
    assert not octk.reaction_outcomes("c1ccncc1", RULE)["outcomes"]
    assert not octk.reaction_outcomes("c1ccoc1", "aromatic chlorination")["major_outcomes"]
