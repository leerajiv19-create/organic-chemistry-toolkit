import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._product_review import _review


def test_hint_is_not_a_preference():
    _, data = _parse_problem("Substrate: C=CCCCO\nReagent: Br2\nProduct formula: C₅H₉OBr")
    assert data["product formula"] == "C5H9BrO"
    result = generate_mechanism("C=CCCCO", "Br2", product_formula=data["product formula"], show=False)
    assert set(result["candidates"].products) == {("BrC[C@H]1CCCO1",), ("BrC[C@@H]1CCCO1",)}
    assert result["status"] == "unranked" and len(result["steps"]) == 6
    assert [x["kind"] for x in result["excluded"]] == ["formula", "formula"]
    wrong = predict_reaction("C=CCCCO", "Br2", product_formula="C5H10O")
    assert wrong["candidates"].empty and len(wrong["excluded"]) == 4
    with pytest.raises(ValueError):
        predict_reaction("C=CCCCO", "Br2", product_formula="C5H9BrO+")


def test_verification_rejects_incorrect_skeleton_and_counts():
    mol = Chem.MolFromSmiles("CC(C)=C")
    rows = [dict(template="alkene hydrogenation", products=(s,), formula=(f,))
            for s, f in [("CCCC", "C4H10"), ("CC(C)CC", "C5H12")]]
    accepted, rejected = _review(mol, rows, "")
    assert not accepted
    assert "skeleton" in rejected[0]["reason"]
    assert "atom counts" in rejected[1]["reason"]


def test_formula_cannot_promote_a_disfavored_path():
    report = predict_reaction("CC=C", "Br2", solvent="methanol", product_formula="C3H6Br2")
    assert not report["candidates"].empty
    assert report["status"] == "unranked" and not report["favored_groups"]
    assert all(item["kind"] == "formula" for item in report["excluded"])
    assert any("conflicts" in note for note in report["notes"])


def test_azide_parity_check():
    result = predict_reaction("CCC[C@H](Br)C", "NaN3", solvent="DMSO")
    assert "inversion confirmed" in result["candidates"].verification.iloc[0]
    assert result["candidates"].formula.iloc[0] == ("C5H11N3",)


def test_reagent_source_independent_of_template_and_group_conservation():
    row = dict(template="alkene hydration", products=("CCO",), formula=("C2H6O",))
    accepted, rejected = _review(Chem.MolFromSmiles("C=C"), [row], "", "HCl")
    assert not accepted and "source for O" in rejected[0]["reason"]
    report = predict_reaction("CCCC(=O)OCCOC(=O)CCC", "NaOH/H2O (excess)", product_formula="C2H6O2")
    group = report["candidates"].iloc[0]
    assert len(group.products) == 5 and group.products.count("[Na+]") == 2
    assert "net atom and charge changes match" in group.verification


def test_cage_is_conditional_and_not_replayed_as_anti():
    flow = generate_mechanism("Br[C@H]1C[C@H]2CC[C@@H]1C2", "NaOtBu", "tBuOH", show=False)
    assert flow["candidates"].products.tolist() == [("C1=C[C@H]2CC[C@@H]1C2",)]
    assert flow["candidates"].iloc[0]["rank"] == "unranked"
    assert "bridgehead" in flow["candidates"].selectivity.iloc[0]
    assert flow["steps"].empty
    assert predict_reaction("BrC1CC2CCC1C2", "NaOtBu")["candidates"].empty


def test_kinetic_capture_requires_explicit_control_and_site():
    diene = "CC1=CCCC=C1"
    result = predict_reaction(diene, "HCl (kinetic)")
    assert set(result["favored_groups"]) == {("C[C@]1(Cl)C=CCCC1",), ("C[C@@]1(Cl)C=CCCC1",)}
    assert result["favored"] is None
    assert not predict_reaction(diene, "HCl (cold)")["favored_groups"]
    assert not predict_reaction(diene, "HCl (kinetic)", temperature=60)["favored_groups"]
    assert not predict_reaction("CC1=CC=CCC1", "HCl (kinetic)")["favored_groups"]
