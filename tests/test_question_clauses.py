"""Keep output scope separate from chemical conditions and workup order."""

import pytest

from organic_chemistry_toolkit import predict_reaction


def test_output_is_not_a_third_chemical_stage():
    label = "O3; Me2S; give all products with counts."
    report = predict_reaction("CCC=C", label)
    assert report["reactivity"]["printed"] == label
    assert report["context"]["conditions"] == "O3; Me2S"
    assert [s["component"] for s in report["context"]["stages"]] == ["o3", "me2s"]
    assert report["candidates"].products.tolist() == [("C=O", "CCC=O")]
    with pytest.raises(ValueError, match="substrate description"):
        predict_reaction("CCC=C", "O3; Me2S; draw products from this ketone.")


def test_low_ph_isolation_requires_a_complete_separate_stage():
    base = "1) aq KOH, heat 2) HCl to pH "
    result = predict_reaction("CCOC(C)=O", base + "1.5; list all products.")
    assert result["candidates"].products.tolist() == [("CC(=O)O", "CCO")]
    for suffix in ("7", "2.1", "1 with another reagent"):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction("CCOC(C)=O", base + suffix)


def test_acylation_retains_remote_aryl_halide():
    report = predict_reaction("O=C(Cl)CCc1ccc(Br)cc1", "excess ethylamine")
    assert report["favored_groups"] == [("CCNC(=O)CCc1ccc(Br)cc1",)]
    assert report["audit"]["independent"][0]["mechanism"] == "pass"
    for substrate in ("O=C(Cl)CCCl", "O=C(Cl)c1ccc(F)cc1", "O=C(Cl)Cc1cc(F)c(F)c(F)c1"):
        assert predict_reaction(substrate, "excess ethylamine")["candidates"].empty


def test_gas_uptake_is_not_a_hydrogen_halide_dose():
    label = ("The alkyne shown below absorbs one equivalent of hydrogen over Lindlar catalyst "
             "in ethyl acetate at 15 °C. Give the product with alkene geometry.")
    result = predict_reaction("CCC#CCCC", label)
    assert result["favored_groups"] == [(r"CC/C=C\CCC",)]
    assert result["resolved_temperature"] == 15
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCC#CCCC", label, solvent="water")
    assert predict_reaction("CCOCC", "1 equivalent hydrogen iodide")["reagent"] == "HI"


def test_two_equivalents_do_not_authorize_partial_displacement():
    label = "two equivalents of sodium azide in DMSO"
    assert not predict_reaction("BrCCCCC", label)["candidates"].empty
    for substrate in ("BrCCCCBr", "BrCCC1CO1", "BrCCC=O"):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction(substrate, label)


def test_stage_metadata_keeps_quench_separate_and_preserves_the_donor():
    label = "1) EtMgBr (1.15 equiv), dry THF, 5 °C, 0.3 M, 45 min; 2) NH4Cl(aq)"
    result = predict_reaction("CCC=O", label)
    context = result["context"]
    assert context["duration"] == "45 min" and context["concentration"] == "0.3 M"
    assert context["temperature_c"] == 5 and context["protic"] is False
    assert result["candidates"].products.tolist() == [("CCC(O)CC",)]
    assert [(x["stage"], x["role"]) for x in context["stages"]] == [
        (1, "ether medium"), (1, "carbon donor; proton sensitive"), (2, "ammonium proton source")]
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCC=O", label, solvent="water")
    with pytest.raises(ValueError, match="duration"):
        predict_reaction("CCC=O", label, solvent="15 min")


@pytest.mark.parametrize("conditions", [
    "one equivalent of sodium borohydride in ethanol for 25 min at 10 °C",
    "1) NaBH4 (1 equiv), EtOH, 10 °C, 25 min; 2) NH4Cl(aq)",
    "Treat this aldehyde with NaBH4 in ethanol at 10 °C for 25 min, followed by an aqueous ammonium chloride workup.",
])
def test_order_of_annotations_does_not_change_reduction(conditions):
    result = predict_reaction("CCC=O", conditions)
    assert result["candidates"].products.tolist() == [("CCCO",)]
    assert result["context"]["duration"] == "25 min"
    assert result["resolved_temperature"] == 10


@pytest.mark.parametrize("label", [
    "EtMgBr (1.1 equiv), THF, NH4Cl(aq), 10 min",
    "EtMgBr (1.1 equiv), THF then NH4Cl(aq), 10 min",
    "EtMgBr (1.1 equiv), THF, 30 min, mystery additive then H2O",
    "NaBH4 (1 equiv), MeOH, 0 min then water",
    "NaBH4 (1 equiv), MeOH, 0.2 M, 0.3 M then water",
    "NaBH4 (1 equiv), MeOH, 20 °C, 30 min, 10 °C then water",
])
def test_metadata_must_not_hide_competing_or_malformed_conditions(label):
    with pytest.raises(ValueError, match="Unsupported|positive|Conflicting"):
        predict_reaction("CCC=O", label)


def test_subject_and_output_order_are_independent_of_reagent_quantity():
    start = "CCCCBr"
    conditions = "1.25 equivalents of sodium cyanide in DMF at 25 °C for 35 minutes"
    for sentence in (
        f"When the bromide shown is treated with {conditions}, which product predominates?",
        f"Predict the product if this primary bromide is exposed to {conditions}. Only connectivity is required.",
    ):
        result = predict_reaction(start, sentence)
        assert result["favored_groups"] == [("CCCCC#N",)]
        assert result["context"]["duration"] == "35 minutes"
        with pytest.raises(ValueError, match="substrate description"):
            predict_reaction("CCCCCl", sentence)
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction("CCC=O", "EtMgBr; alcohol")


@pytest.mark.parametrize("substrate, product", [("C=CCCC", "CCCCCO"), ("C#CCCC", "CCCCC=O")])
def test_bulky_borane_then_oxidation_preserves_reagent_identity(substrate, product):
    label = "1) 9-BBN, THF; 2) H2O2, NaOH(aq)"
    result = predict_reaction(substrate, label)
    assert result["favored_groups"] == [(product,)]
    assert result["audit"]["independent"][0]["mechanism"] == "pass"
    assert "BH3" not in " ".join(result["notes"])
    assert "BH2" not in result["candidates"].stereo.iloc[0]
    assert predict_reaction(substrate, "9-BBN/H2O2", solvent="water")["candidates"].empty
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction(substrate, label, solvent="methanol")
    for bad in ("H2O2, NaOH then 9-BBN, THF", "9-BBN, NaOH, THF, H2O2"):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction(substrate, bad)


def test_distinguish_sulfonate_classes_before_displacement():
    text = "Which product forms when the mesylate is treated with potassium acetate in DMF?"
    assert predict_reaction("CCCOS(=O)(=O)C", text)["reagent"] == "NaOAc"
    with pytest.raises(ValueError, match="substrate description"):
        predict_reaction("CCCOS(=O)(=O)c1ccc(C)cc1", text)


def test_written_duration_stays_in_reaction_stage():
    text = ("Show all organic products obtained by treating the aldehyde with sodium borohydride "
            "in ethanol for fifteen minutes at 10 °C and then quenching with water.")
    result = predict_reaction("CCCCC=O", text)
    assert result["context"]["duration"] == "15 minutes"
    assert result["context"]["temperature_c"] == 10
    assert result["candidates"].products.tolist() == [("CCCCCO",)]
