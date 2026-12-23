"""Check condition transfer through the public API, including conflicting hints."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("start,printed,expected", [
    ("C=CCC", "1. BH₃·THF; 2. NaOH, H₂O₂", "CCCCO"),
    ("C=CCC", "hydrogen + palladium on carbon", "CCCC"),
    ("CC=O", "1) sodium borohydride, ethanol; 2) water", "CCO"),
    ("CC=O", "1. lithium aluminum hydride in dry ether; 2. work-up", "CCO"),
    ("CCOC(=O)CC", "1. DIBAL-H, −78 °C; 2. aqueous work-up", "CCC=O"),
    ("CC(=O)CCCC(C)=O", "1. water, potassium hydroxide; 2. Δ", "CC1=CC(=O)CCC1"),
    ("Cc1ccccc1", "ferric chloride + chlorine", "Cc1ccc(Cl)cc1"),
    ("Cc1ccccc1", "sulfuric acid, nitric acid", "Cc1ccc([N+](=O)[O-])cc1"),
    ("CCC#CC", "2 Na⁰ NH3", "CC/C=C/C"),
    ("CCC#CC", "ammonia 2 equivalents sodium(0)", "CC/C=C/C"),
    ("C=CCC", "HBr ROOR hν", "CCCCBr"),
    ("C=CCC", "H₂O Br₂", "CC[C@H](O)CBr"),
    ("C=CCC", "hydrogen palladium on carbon", "CCCC"),
    ("CCC#CCC", "water HgSO4 sulfuric acid", "CCC(=O)CCC"),
])
def test_equivalent_inputs(start, printed, expected):
    r = predict_reaction(start, printed)
    assert any(Chem.CanonSmiles(expected) in group for group in r["candidates"].products)


@pytest.mark.parametrize("label", [
    "1) water 2) NaBH4", "1. O3; 2. unknown; 3. Me2S", "FeCl3, Br2",
    "NaOH then H2O2 then BH3", "H₂O₂ then ozone", "1. NaOH; 2. HCl; 3. NaOH",
    "Br2, FeBr3, light", "H2, Lindlar catalyst, Pd/C", "heat then hydrazine",
    "HBr ROOR light water", "Br2 water light", "2 Na⁺ NH3", "3 Na⁰ NH3",
    "HCl ROOR hν", "HgSO4 H2O then H2SO4", "H2 Pt(II)", "H2 Pt⁰ Pt⁰", "Br2 H2O,",
])
def test_unknown_component_or_order_is_not_erased(label):
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("CC#CCC", label)


def test_numeric_temperature_and_media_conflicts():
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CCC#CC", "2 Na⁰ NH3", solvent="water")
    r = predict_reaction("CCC(=O)OC", "DIBAL-H, −78 °C then water")
    assert r["resolved_temperature"] == -78 and r["candidates"].products.tolist() == [("CCC=O",)]
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CCC(=O)OC", "DIBAL-H, -78 °C", temperature=20)
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CC=O", "1) LAH, dry THF 2) water", solvent="methanol")


def test_equivalents_control_extent_not_orientation():
    mono = predict_reaction("CCC#CC", "HBr (1.0 eq.)")
    double = predict_reaction("CCC#CC", "2 equivalents hydrogen bromide")
    assert len(mono["candidates"]) == len(double["candidates"]) == 2
    assert all(s.count("Br") == 1 and "=" in s for s, in mono["candidates"].products)
    assert all(s.count("Br") == 2 and "=" not in s for s, in double["candidates"].products)
    assert not double["favored_groups"]


def test_multiple_alkynes_retain_prior_geometry_and_isotopes():
    start = Chem.MolFromSmiles(r"[13CH3]/C=C/C#CC#CC")
    expected = Chem.CanonSmiles(r"[13CH3]/C=C/C=C\C=C/C")
    for label in ("hydrogen, Lindlar catalyst", "Lindlar", "Lindlar catalyst/H₂"):
        for s in Chem.MolToRandomSmilesVect(start, 5, randomSeed=84):
            r = predict_reaction(s, label)
            assert r["candidates"].products.tolist() == [(expected,)]
            check, = r["audit"]["independent"]
            assert check["net_balance"] == check["stereo"] == check["isotopes"] == "pass"


@pytest.mark.parametrize("hand", ["@", "@@"])
def test_nitrogen_workups_retain_alkyl_geometry(hand):
    alkyl = f"C[C{hand}H](CCC)"
    product = Chem.CanonSmiles(alkyl + "N")
    amide = predict_reaction(alkyl + "C(=O)N", "water, bromine, sodium hydroxide")
    imide = predict_reaction(alkyl + "N1C(=O)c2ccccc2C1=O", "NH2NH2; aqueous workup")
    assert amide["candidates"].products.tolist() == [(product,)]
    assert imide["candidates"].products.tolist() == [(product, Chem.CanonSmiles("O=C1NNC(=O)c2ccccc21"))]
    for r in (amide, imide):
        check, = r["audit"]["independent"]
        assert check["net_balance"] == check["stereo"] == "pass"
    assert predict_reaction("CC(=O)NC", "Cl2/NaOH/H2O")["candidates"].empty


def test_distinguish_conditional_ring_preference_and_rearrangement():
    result = predict_reaction("CCc1cccc(CC)n1", "bromine, heat")
    assert len(result["candidates"]) == 2 and not result["favored_groups"]
    assert result["preferred_ring"] == [(Chem.CanonSmiles("CCc1c(Br)ccc(CC)n1"),)]
    r = predict_reaction("O=C1C=CC(CC)(C)C=C1", "sulfuric acid")
    assert len(r["candidates"]) == 2 and not r["favored_groups"]
    assert all(x["mechanism"] == "pass" for x in r["audit"]["independent"])


@pytest.mark.parametrize("start,conditions", [
    ("CC(O)(C)C(O)(CC)CC", "H₂SO₄"),
    ("CC1CCCCC1C(O)CC", "HCl, heat"),
    ("CCCN(C)C", "1. hydrogen peroxide; 2. heat; appropriate work-up"),
])
def test_replay_with_condition_text(start, conditions):
    r = generate_mechanism(start, conditions, show=False)
    assert len(r["candidates"]) and r["steps"].independent_electrons.eq("pass").all()
    assert r["steps"].path.nunique() == len(r["candidates"])


@pytest.mark.parametrize("label", ["H₂, Lindlar Cat.", "Lindlar’s cat, hydrogen", "H2/Lindlar's catalyst"])
def test_poisoned_catalyst_prefers_syn_internal_alkene(label):
    result = predict_reaction("CCC#CCCC", label)
    assert result["favored_groups"] == [(r"CC/C=C\CCC",)]
    assert not predict_reaction("CCC#CCCC", label, temperature=100)["favored_groups"]


def test_thermal_bromination_uses_same_propagation_only_for_saturated_hydrocarbon():
    thermal = predict_reaction("CCC(C)CC", "heat, bromine", enumerate_faces=True)
    light = predict_reaction("CCC(C)CC", "Br2/hv", enumerate_faces=True)
    assert thermal["favored_groups"] == light["favored_groups"] != []
    assert any("homolysis" in note for note in thermal["notes"])
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CCC(C)CC", "Br2, heat, -20 °C")
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("C=CCC", "Br2, heat")
