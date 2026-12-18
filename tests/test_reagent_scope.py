"""Existing names should work for supported input forms without guessing workups."""
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("start,expected", [
    ("C#C", "C=C"), ("C#CCCCC", "C=CCCCC"), ("C#C/C=C/c1ccccc1", "C=C/C=C/c1ccccc1"),
    ("CC#CCC", r"C/C=C\CC"),
])
def test_lindlar_terminal_and_internal(start, expected):
    group = (Chem.CanonSmiles(expected),)
    assert kit.reaction_outcomes(start, "Lindlar reduction")["outcomes"] == [group]
    assert kit.predict_reaction(start, "Lindlar")["candidates"].products.tolist() == [group]


@pytest.mark.parametrize("operation,partner,expected", [
    ("acetylide alkylation", "CCBr", "C#CCC"),
    ("acetylide carbonyl addition", "CCCCCC=O", "C#CC(O)CCCCC"),
])
def test_charge_and_input_order(operation, partner, expected):
    for a, b, donor in [("C#[C-]", partner, 0), (partner, "C#[C-]", 1)]:
        r = kit.reaction_outcomes(a, operation, b, explain=True)
        assert r["outcomes"] == [(Chem.CanonSmiles(expected),)]
        assert r["ranked_outcomes"][0]["why"]["changes"]["template_sites"][1] == (donor, 1)
    assert kit.reaction_outcomes("C#C", operation, partner)["outcomes"] == r["outcomes"]


def test_acetylide_scope():
    for s in ["C#CCCCC", "[C-]#CCCCC"]:
        assert kit.reaction_outcomes(s, "acetylide methylation")["outcomes"] == [("CC#CCCCC",)]
    for s in ["CC#CCC", "C#CCO", "C#CCC(=O)O", "[2H]C#CC"]:
        assert not kit.reaction_outcomes(s, "acetylide methylation")["outcomes"]
    assert not kit.reaction_outcomes("CC#[C-]", "acetylide alkylation", "CC(Br)C")["outcomes"]
    assert not kit.reaction_outcomes("CC#[C-]", "acetylide carbonyl addition", "OCCC=O")["outcomes"]


def test_phenoxide_and_alkyl_sulfonate_scope():
    name = "Williamson ether synthesis"
    assert kit.reaction_outcomes("CCI", name, "Oc1ccccc1")["outcomes"] == [("CCOc1ccccc1",)]
    assert kit.reaction_outcomes("OC1CCCC1", name, "COS(=O)(=O)c1ccc(C)cc1")["outcomes"] == [("COC1CCCC1",)]
    for s in ["Brc1ccccc1", "CC(Br)C", "CC(C)(C)CBr", "CC(C)OS(=O)(=O)C"]:
        assert not kit.reaction_outcomes("Oc1ccccc1", name, s)["outcomes"]


def test_wolff_kishner_aldehyde_not_ester():
    name = "Wolff-Kishner reduction"
    assert kit.reaction_outcomes("O=CCc1ccccc1", name)["outcomes"] == [("CCc1ccccc1",)]
    assert not kit.reaction_outcomes("COC=O", name)["outcomes"]


@pytest.mark.parametrize("start,alignment,product", [
    ("CC/C=C/Cl", "syn", "C#CCC"),
    (r"Cl/C=C\C", "anti", "C#CC"),
    ("c1ccccc1/C(Br)=C/C", "anti", "CC#Cc1ccccc1"),
    ("ClC=C", "anti available", "C#C"),
    ("CCC=CCl", "unspecified", "C#CCC"),
])
def test_vinylic_hydrogen_not_just_ez(start, alignment, product):
    for key, count in [("NaNH2", 1), ("NaNH2 then H3O+", 2)]:
        p = kit.predict_reaction(start, key)
        row, = p["candidates"].itertuples()
        assert row.products == (product,) and row.changes["alignment"] == alignment
        check, = p["audit"]["independent"]
        assert check["mechanism"] == check["net_balance"] == "pass"
        steps = kit.generate_mechanism(start, key, show=False)["steps"]
        assert len(steps) == count and set(steps.independent_electrons) == {"pass"}
        assert len(steps.iloc[0].transfers) == 3
        assert ("[NH4+]" in Chem.CanonSmiles(steps.iloc[-1].after)) == (count == 2)


@pytest.mark.parametrize("start", ["CC(Cl)=C", "Cl/C=C/C"])
def test_excess_amide_and_later_quench(start):
    steps = kit.generate_mechanism(start, "2 equiv NaNH2 then H3O+", show=False)["steps"]
    assert len(steps) == 3 and set(steps.independent_electrons) == {"pass"}
    assert "[C-]" in steps.iloc[1].after
    assert Chem.CanonSmiles(steps.iloc[2].after) == Chem.CanonSmiles("C#CC.N.N.O.[Cl-]")


def test_vinyl_scope_and_conditions():
    for s in ["ClC=C(C)C", "ClC1=CCCCC1", "ClC=CCO", "ClC=CCl", "ClC=CC=C"]:
        assert kit.predict_reaction(s, "NaNH2 then H3O+")["candidates"].empty
    assert kit.predict_reaction("ClC=C", "NaNH2", "water")["candidates"].empty
    assert kit.predict_reaction("CC(Cl)=CC", "2 equiv NaNH2 then H3O+")["candidates"].empty
