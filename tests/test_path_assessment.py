"""Check pathways, not just which molecule the answer key draws."""
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


def _products(s, reagent, medium="", **options):
    report = predict_reaction(s, reagent, medium, **options)
    return {row.products[0]: row for row in report["candidates"].itertuples()}


@pytest.mark.parametrize("s,reagent,medium,minor", [
    ("CC1=CCCCC1", "HBr", "", "CC1CCCCC1Br"),
    ("CC=C(C)C", "HCl", "CHCl3", "CC(C)C(C)Cl"),
    ("C=CC(C)C", "HBr", "CHCl3", "CC(C)C(C)Br"),
])
def test_textbook_secondary_capture_examples(s, reagent, medium, minor):
    # Bruice 8e printed pp. 242 and 248, major and minor connectivities.
    for start in (s, Chem.MolToSmiles(Chem.MolFromSmiles(s), rootedAtAtom=2, canonical=False)):
        row = _products(start, reagent, medium)[minor]
        assert row.assessment == "minor candidate" and row.rank == "alternative"
        assert "secondary" in row.assessment_reason


def test_same_chloride_different_routes_and_missing_medium():
    direct = _products("C=CC(C)C", "HCl")
    assert not any(r.rank == "favored" for r in direct.values())
    assert direct["CC(C)C(C)Cl"].assessment == "plausible, uncertain"
    assert direct["CC(C)CCCl"].assessment == "mechanistically unfavorable"
    assert direct["CCC(C)(C)Cl"].assessment == "plausible, uncertain"


def test_minor_groups_require_supported_competition():
    report = predict_reaction("CC1=CCCCC1", "HBr")
    assert report["minor_groups"] == [("CC1CCCCC1Br",)]
    assert report["favored_groups"] == [("CC1(Br)CCCCC1",)]
    assert set(report["candidates"].products) == set(report["favored_groups"] + report["minor_groups"])
    assert not predict_reaction("C=CC(C)C", "HCl")["minor_groups"]
    assert not predict_reaction("C=CCC", "HBr")["minor_groups"]


def test_radical_initiation_reverses_orientation_and_explanation():
    polar = _products("C=CCC", "HBr")
    radical = _products("C=CCC", "HBr/ROOR")
    assert polar["CCCCBr"].assessment == radical["CCC(C)Br"].assessment == "mechanistically unfavorable"
    assert polar["CCC(C)Br"].assessment == radical["CCCCBr"].assessment == "favored candidate"
    assert "primary carbon radical" in radical["CCC(C)Br"].assessment_reason
    assert "positive charge" in polar["CCCCBr"].assessment_reason


@pytest.mark.parametrize("s", ["C=C", "C=Cc1ccccc1", "C=CC=C", "C=C1CC1", "C=CCCO", "[13CH2]=CC"])
def test_no_simple_cation_assessment_outside_scope(s):
    assert not any(row.assessment == "mechanistically unfavorable" for row in _products(s, "HBr").values())


def test_replay_is_not_evidence_that_primary_cation_is_observable():
    report = generate_mechanism("C=CC(C)CC", "H2O/H+", "water", show=False)
    weak, = [r for r in report["candidates"].itertuples() if r.assessment == "mechanistically unfavorable"]
    assert weak.products == ("CCC(C)CCO",) and report["steps"].verified.all()
    assert any(f"Path {weak.Index+1} is mechanistically unfavorable" in text for text in report["notes"])
    assert not any("is mechanistically unfavorable" in text for text in generate_mechanism(
        "C=CC(C)CC", "H2O/H+", "water", path_number=1, show=False)["notes"])


def test_formula_does_not_promote_dihalide():
    report = predict_reaction("CC/C(C)=C/CC", "Br2", "MeOH", product_formula="C7H14Br2")
    assert not report["favored_groups"]
    assert len(report["candidates"]) == 2
    assert set(report["candidates"].assessment) == {"not assessed"}


def test_both_directors_disfavor_one_pair_only():
    for substrate in ("COc1ccc([N+](=O)[O-])cc1", "O=[N+]([O-])c1ccc(OC)cc1"):
        rows = _products(substrate, "Br2/FeBr3")
        assert rows["COc1ccc([N+](=O)[O-])c(Br)c1"].assessment == "mechanistically unfavorable"
        assert rows["COc1ccc([N+](=O)[O-])cc1Br"].assessment == "favored candidate"
    assert all("nitro" not in r.assessment_reason for r in _products("COc1ccccc1", "Br2/FeBr3").values())
