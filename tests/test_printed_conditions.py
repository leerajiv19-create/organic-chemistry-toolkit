"""Public calls with altered drawings, order, stoichiometry and partner identity."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("label", ["(1) LAH (2) H₂O", "1) excess LiAlH4, 2) workup",
                                   "lithium aluminium hydride → aqueous workup"])
def test_numbered_reduction(label):
    result = predict_reaction("CC(=O)N1CCCCC1", label)
    assert result["candidates"].products.tolist() == [("CCN1CCCCC1",)]


@pytest.mark.parametrize("label", ["1. H2O; 2. LiAlH4", "1) LAH 3) water", "NaH then MeI then HCl",
                                   "a base", "heat", "hv, Dis", "HO⁻, heat", "CH3I then NaH",
                                   "Br2 + FeBr3 + Br2", "FeBr3 then Br2"])
def test_no_truncated_or_reordered_instructions(label):
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("CCO", label)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_oxygen_alkylation_retains_the_alcohol_carbon(tag):
    start = f"C[C{tag}H](O)CCC"
    expected = Chem.CanonSmiles(f"C[C{tag}H](OCC)CCC")
    for label in ("1) sodium hydride 2) ethyl bromide", "NaH then EtBr"):
        result = predict_reaction(start, label, solvent="THF")
        assert result["candidates"].products.tolist() == [(expected,)]
        assert result["audit"]["independent"][0]["net_balance"] == "pass"
        steps = generate_mechanism(start, label, show=False)["steps"]
        assert steps.independent_electrons.tolist() == ["pass", "pass"]
    assert predict_reaction(start, "NaH then MeI", solvent="water")["candidates"].empty
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction(start, "NaH then MeI", second="CCBr")


@pytest.mark.parametrize("amine", ["diethylamine", "CCNCC"])
def test_amine_identity_and_nitro_position(amine):
    ring = "Brc1ccccc1[N+](=O)[O-]"
    result = generate_mechanism(ring, amine, show=False)
    assert result["candidates"].products.tolist() == [(Chem.CanonSmiles("CCN(CC)c1ccccc1[N+](=O)[O-]"),)]
    assert result["steps"].independent_electrons.tolist() == ["pass"] * 3
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction(ring, amine, second="pyrrolidine")
    assert predict_reaction("Fc1cccc([N+](=O)[O-])c1", "alkylamine/SNAr", second=amine)["candidates"].empty


def test_complete_hofmann_groups_and_inventory():
    start = "CC[N+](C)(C)CC(C)C"
    r = predict_reaction(start, "hydroxide ion, heat")
    assert list(r["favored_groups"]) == [("C=C", "CC(C)CN(C)C")]
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in r["audit"]["independent"])
    assert generate_mechanism(start, "OH⁻, Δ", show=False)["steps"].independent_electrons.tolist() == ["pass"] * 2


def test_exhaustive_oxidation_and_cold_control():
    start = "CCCc1ccc(CC)cc1"
    r = predict_reaction(start, "chromic acid, heat")
    assert r["candidates"].products.tolist() == [(Chem.CanonSmiles("O=C(O)c1ccc(C(=O)O)cc1"),)]
    assert r["audit"]["independent"][0]["net_balance"] == "pass"
    assert predict_reaction(start, "H₂CrO₄, heat", temperature=0)["candidates"].empty


def test_fused_rings_and_replay():
    for start in ("O=C1CCCC1CCC(C)=O", "O=C1CCCCC(=O)CCCC1"):
        r = generate_mechanism(start, "aqueous base", show=False)
        assert set(r["candidates"].template) == {"intramolecular aldol addition", "intramolecular aldol condensation"}
        assert r["steps"].independent_electrons.tolist() == ["pass"] * 8
        assert not predict_reaction(start, "a base")["favored_groups"]


def test_photochemical_rotation_and_mismatched_instruction():
    start = "CC/C=C/C=C/CCC"
    r = predict_reaction(start, "hν, disrotatory")
    assert len(set(r["candidates"].products)) == 2
    assert all(s.count("@") >= 2 for s, in r["candidates"].products)
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction(start, "light, conrotation")


def test_wittig_spelling_and_inventory():
    for label in ("Ph3P=CHEt", "Ph₃P⁺-CH(−)CH₂CH₃"):
        result = predict_reaction("CC(C)=O", label)
        assert result["candidates"].products.tolist() == [("CCC=C(C)C", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1")]
