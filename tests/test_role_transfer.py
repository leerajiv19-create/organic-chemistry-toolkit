"""Donor identity, inversion and nitrogen provenance in composed operations."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import (
    generate_mechanism,
    plan_retrosynthesis,
    predict_reaction,
    reaction_outcomes,
)
from organic_chemistry_toolkit._role_engine import _compile


@pytest.mark.parametrize("salt,tail", [
    ("sodium ethanoate", "C"), ("potassium propionate", "CC"),
    ("sodium butyrate", "CCC"), ("CH3CH2CH2COOK", "CCC"),
    ("CH3(CH2)4COONa", "CCCCC"), ("potassium dodecanoate", "C" * 11),
    ("sodium benzoate", "c1ccccc1"), ("[K+].O=C([O-])[C@H](C)CC", "[C@H](C)CC"),
])
def test_acyl_identity_through_inversion(salt, tail):
    label = f"MsCl, Et3N then {salt} in DMF then KOH, water, heat"
    start = "CC[C@H](O)CC[C@@H](C)CC"
    report = predict_reaction(start, label)
    row, = report["candidates"].itertuples()
    _, substitution, cleavage = row.changes["steps"]
    assert substitution["product"] == Chem.CanonSmiles(f"CC[C@@H](OC(=O){tail})CC[C@@H](C)CC")
    assert cleavage["coproducts"] == (Chem.CanonSmiles("[O-]C(=O)" + tail),)
    assert row.products == (Chem.CanonSmiles("CC[C@@H](O)CC[C@@H](C)CC"),)
    assert not report["favored_groups"]
    assert generate_mechanism(start, label, show=False)["steps"].independent_electrons.tolist() == ["pass"] * 6


@pytest.mark.parametrize("salt", [
    "sodium isobutyrate", "CH3(CH2)0COONa", "potassium benzoate in water",
    "[Na+].O=C([O-])C(O)C", "[O-]C(=O)CC(=O)[O-]", "[O-]C(=O)OC", "[O-]C(=O)C=C",
])
def test_no_guessing_ambiguous_or_out_of_scope_donors(salt):
    assert not _compile("TsCl, Et3N then " + salt)


def test_azide_reduction_preserves_attached_nitrogen_and_both_hydrogens():
    start = "CC[C@H](Br)CCC"
    label = "KN3 then LAH then water"
    report = predict_reaction(start, label)
    candidate, = report["candidates"].itertuples()
    assert candidate.products == (Chem.CanonSmiles("CC[C@@H](N)CCC"),)
    carbon, attached, middle, terminal = candidate.changes["steps"][-1]["site"]
    flow = generate_mechanism(start, label, show=False)
    assert any("triazenide" in note for note in flow["notes"])
    assert flow["steps"].independent_electrons.tolist() == ["pass"] * 4
    parser = Chem.SmilesParserParams()
    parser.removeHs = False
    before, after = (Chem.MolFromSmiles(text, parser) for text in
                     (flow["steps"].mapped_before.iloc[0], flow["steps"].mapped_after.iloc[-1]))
    atoms = {a.GetAtomMapNum(): a for a in after.GetAtoms()}
    assert after.GetBondBetweenAtoms(atoms[middle].GetIdx(), atoms[terminal].GetIdx()).GetBondTypeAsDouble() == 3
    hydride, = [a.GetAtomMapNum() for a in before.GetAtoms() if a.GetAtomicNum() == 1 and a.GetFormalCharge() == -1]
    neighbors = {a.GetAtomMapNum() for a in atoms[attached].GetNeighbors()}
    proton, = neighbors - {carbon, hydride}
    assert {carbon, hydride} <= neighbors
    source = next(a for a in before.GetAtoms() if a.GetAtomMapNum() == proton)
    assert source.GetNeighbors()[0].GetAtomicNum() == 8


@pytest.mark.parametrize("hand,opposite", [("@", "@@"), ("@@", "@")])
def test_two_displacements_cannot_invert_an_alcohol(hand, opposite):
    start = f"CC[C{hand}H](O)CCC"
    target = f"CC[C{opposite}H](O)CCC"
    bromide = Chem.CanonSmiles(f"CC[C{opposite}H](Br)CCC")
    assert reaction_outcomes(start, "alcohol to bromide")["outcomes"] == [(bromide,)]
    options = {"carbon_stock": True, "max_nodes": 12, "show": False}
    assert not plan_retrosynthesis(target, [start], max_steps=2, **options)["found"]
    assert not plan_retrosynthesis(target, [start], exclude=["sulfonate to acetate"], **options)["found"]
    answer = plan_retrosynthesis(target, [start], **options)
    assert answer["steps"].reaction.tolist() == ["alcohol mesylation", "sulfonate to acetate", "ester hydrolysis"]
    assert answer["steps"].check.eq("exact_match").all()
    assert answer["routes"].stock_carbons.tolist() == [6]
    assert answer["steps"].iloc[-1].coproducts == ("CC(=O)O",)


@pytest.mark.parametrize("group,external", [
    ("N", 0), ("N=[N+]=[N-]", 0), ("C#N", 1), ("SC", 1), ("Sc1ccccc1", 6), ("OC(C)=O", 2),
])
def test_autonomous_displacement_carbon_budget(group, external):
    start = "CC[C@H](O)CCC"
    target = f"CC[C@@H]({group})CCC"
    options = {"stock_only": True, "max_nodes": 20, "max_steps": 3 if group == "N" else 2, "top": 1, "show": False}
    result = plan_retrosynthesis(target, [start], **options)
    assert result["routes"].outside_stock.tolist() == [external]
    assert result["steps"].check.eq("exact_match").all()
    assert result["steps"].iloc[-1].forward_product == Chem.CanonSmiles(target)
    if external:
        assert not plan_retrosynthesis(target, [start], carbon_stock=True, **options)["found"]
