"""Cross stage annotation, reaction scope and inventory independently of exam rows."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("text", [
    "(a) LAH (excess), dry THF; (b) acidic work-up",
    "1. excess lithium aluminum hydride in dry tetrahydrofuran 2. water",
])
def test_annotated_hydride_preserves_excess_and_dry_medium(text):
    source = "COC(=O)CCC(C)=O"
    report = predict_reaction(source, text)
    assert report["reagent"] == predict_reaction(source, "excess LAH then water")["reagent"]
    assert report["resolved_solvent"].lower() == "dry thf"
    assert report["favored_groups"] == [(Chem.CanonSmiles("OCCCC(O)C"), "CO")]
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction(source, text, solvent="water")


@pytest.mark.parametrize("label", [
    "(a) LAH (c) water", "(a) LAH (ii) water", "LAH in ethanol then aqueous ammonium chloride",
    "hydrogen (2 atm) over Lindlar catalyst", "hydrogen (1 atm), palladium(II)",
    "sodium azide (0.2 equiv.) in DMF", "ethylmagnesium bromide, NH4Cl(aq)",
    "sodium ethoxide in ethanol, reflux, NaCN",
])
def test_annotation_does_not_authorize_incomplete_or_conflicting_labels(label):
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("CCCCBr", label)


def test_separated_arene_hydration_preserves_remote_hand_and_catalyst():
    source = "C#CC[C@H](C)c1ccccc1"
    label = "catalytic mercuric sulfate in aqueous sulfuric acid"
    result = generate_mechanism(source, label, show=False)
    assert predict_reaction(source, label)["favored_groups"] == [(Chem.CanonSmiles("CC(=O)C[C@H](C)c1ccccc1"),)]
    assert result["steps"].independent_electrons.tolist() == ["pass"] * 5
    assert predict_reaction("C#Cc1ccccc1", label)["candidates"].empty


def test_aprotic_thiolate_preference_requires_accessible_site():
    label = "sodium thiophenolate (1.3 equiv.) in dimethyl sulfoxide"
    assert predict_reaction("CCCCBr", label)["favored_groups"] == [("CCCCSc1ccccc1",)]
    assert not predict_reaction("CC(C)CBr", label)["favored_groups"]


def test_terminal_hydroboration_ranking_checks_competing_sites():
    label = "borane–THF complex followed by basic peroxide (KOH)"
    assert predict_reaction("C=CCCCOC", label)["favored_groups"] == [("COCCCCCO",)]
    for source in ("C=CCCC=O", "C=CCCCO", "C=CCCC=C"):
        assert not predict_reaction(source, label)["favored_groups"]
