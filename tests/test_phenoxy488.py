"""Phenyl chloroformate supplies the urea carbonyl; phenoxy exits intact."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _phenoxy488 as rules


def _check(name, feeds, products):
    report = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)
    row, = report["ranked_outcomes"]
    assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, products))
    origins = row["why"]["changes"]["product_origins"]
    assert Counter(ref for group in origins for ref in group) == Counter(
        (slot, atom.GetIdx()) for slot, feed in enumerate(feeds)
        for atom in Chem.MolFromSmiles(feed).GetAtoms())


@pytest.mark.parametrize("name,forward,reverse,note,feeds,products", list(rules._families()))
def test_examples_and_exact_reverse_replay(name, forward, reverse, note, feeds, products):
    _check(name, feeds, products)
    assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
               and Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("stereo", ["@", "@@", ""])
def test_labelled_atoms_and_remote_configuration(stereo):
    arm = f"C[C{stereo}H](F)" if stereo else "CC(F)"
    masked = arm + "[15NH][13C](=[18O])[18O]c1ccccc1"
    _check(rules._CAPTURE, (arm + "[15NH2]", "[37Cl][13C](=[18O])[18O]c1ccccc1"),
           (masked, "[37ClH]"))
    for name, partner, attached in (
        (rules._PRIMARY, "C[15NH2]", "[15NH]C"),
        (rules._SECONDARY, "C[15NH]CC", "[15N](C)CC"),
    ):
        _check(name, (masked, partner),
               (arm + "[15NH][13C](=[18O])" + attached, "[18OH]c1ccccc1"))


def test_both_primary_cuts_and_no_ring_opening():
    _, _, reverse, *_ = list(rules._families())[1]
    rx = rdChemReactions.ReactionFromSmarts(reverse)
    cuts = rx.RunReactants((Chem.MolFromSmiles("CNC(=O)NCC"),))
    assert {tuple(map(Chem.MolToSmiles, pair)) for pair in cuts} == {
        ("CNC(=O)Oc1ccccc1", "CCN"), ("CCNC(=O)Oc1ccccc1", "CN")}
    for _, _, reverse, *_ in rules._families():
        rx = rdChemReactions.ReactionFromSmarts(reverse)
        for cyclic in ("O=C1NCCN1", "O=C1NCCN1C"):
            assert not rx.RunReactants((Chem.MolFromSmiles(cyclic),))


def test_explicit_carbon_stock_and_tertiary_alcohol():
    goal = "F[C@H](C)N[13C](=O)N1CCC(C)(O)CC1"
    stock = ["F[C@H](C)N", "O=[13C](Cl)Oc1ccccc1", "N1CCC(C)(O)CC1"]

    def plan(feeds):
        return octk.plan_retrosynthesis(
            goal, feeds, stock_only=True, carbon_stock=True, strict_stereo=True,
            final_reaction=rules._SECONDARY, first_match=True, forward_depth=0,
            max_steps=2, max_nodes=30, show=False)

    first, second = plan(stock)["steps"].itertuples()
    assert (first.reaction, second.reaction) == (rules._CAPTURE, rules._SECONDARY)
    assert first.check == second.check == "exact_match"
    assert second.depends_on == (1,)
    assert not plan([stock[0], "O=C(Cl)Oc1ccccc1", stock[2]])["found"]
    assert not plan(["F[C@@H](C)N", *stock[1:]])["found"]


@pytest.mark.parametrize("amine", [
    "N", "CN(C)C", "NCCN", "CC(=O)N", "CC(=O)NC", "NCCO", "NC(C)CO",
    "NCC(O)C", "NCCS", "[2H]NCC", "NCCBr", "NC1CO1", "Nc1ccc(O)cc1",
    "NCC(=O)Cl", "NCC=O", "NCC(C)(O)OC", "NCC[NH3+]",
])
def test_competitors_and_invalid_partners(amine):
    assert not octk.reaction_outcomes(amine, rules._CAPTURE, "ClC(=O)Oc1ccccc1")["outcomes"]
    for name in rules._STEPS[1:]:
        assert not octk.reaction_outcomes("CNC(=O)Oc1ccccc1", name, amine)["outcomes"]


@pytest.mark.parametrize("group", ["OC", "OCC", "OCc1ccccc1", "Oc1ccc(F)cc1", "Oc1ccccn1", "Sc1ccccc1"])
def test_wrong_leaving_group(group):
    assert not octk.reaction_outcomes("CN", rules._CAPTURE, "ClC(=O)" + group)["outcomes"]
    assert not octk.reaction_outcomes("CNC(=O)" + group, rules._PRIMARY, "CN")["outcomes"]


def test_nitrogen_substitution_limits():
    for amine in ("CNC", "CN1CCC(N)CC1"):
        assert not octk.reaction_outcomes(amine, rules._CAPTURE, "ClC(=O)Oc1ccccc1")["outcomes"]
    for donor in ("CN(C)C(=O)Oc1ccccc1", "NC(=O)Oc1ccccc1", "NCCNC(=O)Oc1ccccc1"):
        assert not octk.reaction_outcomes(donor, rules._PRIMARY, "CN")["outcomes"]
