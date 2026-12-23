"""Exact stereochemistry and stock accounting for removable groups."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


RELEASE = "N-acyl oxazolidinone reductive cleavage"
UNMASK = "N-benzhydryl amine deprotection"


@pytest.mark.parametrize("alpha", ["@", "@@"])
@pytest.mark.parametrize("ring", ["@", "@@"])
def test_cleavage_preserves_both_centers_and_carbonyl_labels(alpha, ring):
    auxiliary = f"N1C(=O)OC[C{ring}H]1C"
    side = f"C[C{alpha}H](F)"
    mol = Chem.MolFromSmiles(side + "[13C](=[18O])" + auxiliary)
    expected = tuple(sorted(map(Chem.CanonSmiles, (side + "[13CH2][18OH]", auxiliary))))
    for source in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        result = octk.reaction_outcomes(source, RELEASE, explain=True)
        assert result["outcomes"] == [expected]
        refs = result["ranked_outcomes"][0]["why"]["changes"]["product_origins"]
        assert sorted(ref for group in refs for ref in group) == [(0, i) for i in range(mol.GetNumAtoms())]


@pytest.mark.parametrize("ring", ["@", "@@"])
def test_planar_enolate_faces_are_candidates_not_a_third_isomer(ring):
    auxiliary = f"N1C(=O)OC[C{ring}H]1C"
    start = "C[13CH2]C(=O)" + auxiliary
    result = octk.reaction_outcomes(start, "enolate alkylation", "CCI")
    assert not result["major_outcomes"]
    assert set(result["product_outcomes"]) == {
        (Chem.CanonSmiles(f"CC[13C{face}H](C)C(=O)" + auxiliary),) for face in ("@", "@@")}
    for face in ("@", "@@"):
        target = f"CC[13C{face}H](C)CO"
        plan = octk.plan_retrosynthesis(target, [start, "CCI"], max_steps=2, forward_depth=2,
                                        stock_only=True, carbon_stock=True, top=1, show=False)
        first, last = plan["steps"].itertuples()
        assert first.alternatives == 1 and last.reaction == RELEASE
        assert last.forward_product == Chem.CanonSmiles(target)
        assert last.coproducts == (Chem.CanonSmiles(auxiliary),)
        assert Counter(ref[1] for ref in last.route_origins.values()) == {Chem.CanonSmiles(start): 3, "CCI": 2}


@pytest.mark.parametrize("source", [
    "CCC(=O)N1CCCC1", "CCC(=O)N1C(=O)NCC1", "N1C(=O)OCC1",
    "O=CCC(=O)N1C(=O)OCC1", "CC(=O)CC(=O)N1C(=O)OCC1", "COC(=O)CC(=O)N1C(=O)OCC1",
])
def test_no_invented_auxiliary_or_selective_hydride(source):
    assert not octk.reaction_outcomes(source, RELEASE)["outcomes"]


def test_diphenylmethane_carries_methine_label_away():
    source = "C[C@H](F)C[15NH][13CH](c1ccccc1)c1ccccc1"
    result = octk.reaction_outcomes(source, UNMASK)
    assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, (
        "C[C@H](F)C[15NH2]", "c1ccc([13CH2]c2ccccc2)cc1"))))]


@pytest.mark.parametrize("source", [
    "CCNCc1ccccc1", "CCNC(c1ccc(F)cc1)c1ccccc1", "CC(=O)NC(c1ccccc1)c1ccccc1",
    "C=CCNC(c1ccccc1)c1ccccc1", "N#CCCNC(c1ccccc1)c1ccccc1",
    "CCN(Cc1ccccc1)C(c1ccccc1)c1ccccc1",
])
def test_no_wrong_mask_or_competing_hydrogenolysis(source):
    assert not octk.reaction_outcomes(source, UNMASK)["outcomes"]


def test_repeated_formaldehyde_feed_before_unmasking_a_second_amine():
    source = "N#CCC1CCN(C(c2ccccc2)c2ccccc2)CC1"
    target = "[13CH3]N([13CH3])CCC1CCNCC1"
    plan = octk.plan_retrosynthesis(target, [source, "[13CH2]=O"], max_steps=4, max_nodes=60,
                                    forward_depth=2, stock_only=True, carbon_stock=True, top=1, show=False)
    steps = plan["steps"]
    assert steps.reaction.tolist() == ["LiAlH4 nitrile reduction", "reductive amination",
                                       "secondary amine reductive amination", UNMASK]
    assert not steps.alternatives.any()
    assert Counter(ref[1] for ref in steps.iloc[-1].route_origins.values()) == {
        Chem.CanonSmiles(source): 7, "[13CH2]=O": 2}
    assert not octk.plan_retrosynthesis("CCN[13CH3]", ["CCN", "C=O"], max_steps=1,
                                        stock_only=True, carbon_stock=True, show=False)["found"]
