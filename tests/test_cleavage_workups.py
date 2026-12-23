"""Substitution, elimination, quench and successive carbon transfers."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("start,reagent,products,kind,count", [
    ("CC(C)(C)Oc1ccccc1", "HBr", "CC(C)(C)Br.Oc1ccccc1", "SN1", 3),
    ("CC(C)COc1ccccc1", "HBr", "CC(C)CBr.Oc1ccccc1", "SN2", 2),
    ("CCOc1ccccc1", "HI", "CCI.Oc1ccccc1", "SN2", 2),
    ("CC(C)(C)Oc1ccccc1", "TFA", "C=C(C)C.Oc1ccccc1", "E1", 3),
    ("CCC(=O)N", "CH3MgBr", "CCC(N)=O.C", "proton transfer", 2),
    ("CC(=O)NC", "EtMgBr", "CNC(C)=O.CC", "proton transfer", 2),
    ("COC(=O)OC", "PhMgBr", "OC(c1ccccc1)(c1ccccc1)c1ccccc1",
     "successive acyl substitution and addition", 8),
    ("CCOC(=O)OCC", "MeMgBr", "CC(C)(C)O", "successive acyl substitution and addition", 8),
])
def test_products_formed_together(start, reagent, products, kind, count):
    report = kit.generate_mechanism(start, reagent, show=False)
    row, = report["candidates"].itertuples()
    assert Chem.CanonSmiles(".".join(row.products)) == Chem.CanonSmiles(products)
    assert row.mechanism == kind
    audit, = kit.predict_reaction(start, reagent)["audit"]["independent"]
    assert audit["mechanism"] == audit["skeleton"] == audit["net_balance"] == "pass"
    steps = report["steps"]
    assert len(steps) == count and set(steps.independent_electrons) == {"pass"}
    assert steps.charge.nunique() == 1
    if count == 8:
        assert row.changes["coproducts"].count("CO" if reagent == "PhMgBr" else "CCO") == 2
    if kind == "proton transfer":
        assert "[N" in steps.iloc[0].after and "[Mg+]" in steps.iloc[0].after


@pytest.mark.parametrize("start,hx,expected", [
    ("c1ccccc1OC1CCCCC1", "HI", "Oc1ccccc1.IC1CCCCC1"),
    ("C[C@H](Oc1ccccc1)CCC", "HBr", "Oc1ccccc1.C[C@@H](Br)CCC"),
    ("C[C@@H](Oc1ccc(C)cc1)CC", "HI", "Oc1ccc(C)cc1.C[C@H](I)CC"),
])
def test_secondary_aryl_ether_direct_path(start, hx, expected):
    for text in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 5, randomSeed=99):
        report = kit.predict_reaction(text, hx)
        row, = report["candidates"].itertuples()
        assert Chem.CanonSmiles(".".join(row.products)) == Chem.CanonSmiles(expected)
        assert not report["favored_groups"]
        audit, = report["audit"]["independent"]
        assert audit["mechanism"] == audit["net_balance"] == "pass"
        assert "fail" not in audit.values()
        flow = kit.generate_mechanism(text, hx, show=False)
        assert flow["steps"].independent_electrons.tolist() == ["pass", "pass"]


@pytest.mark.parametrize("start,reagent,solvent", [
    ("CC(Oc1ccccc1)C(C)C", "HI", ""), ("CC(Oc1ccccc1)c1ccccc1", "HBr", ""),
    ("C1CC1Oc1ccccc1", "HI", ""),
    ("c1ccccc1Oc1ccccc1", "HI", ""), ("CCOc1ccccc1", "TFA", ""),
    ("CC(C)(C)COc1ccccc1", "HI", ""), ("CCC(=O)N", "MeMgBr", "water"),
    ("OCCC(=O)N", "MeMgBr", ""), ("COC(=O)OC", "PhMgBr", "MeOH"),
])
def test_no_unsupported_cleavage_or_transfer(start, reagent, solvent):
    assert kit.predict_reaction(start, reagent, solvent)["candidates"].empty


def test_anti_ring_opening_and_new_bond_geometries():
    trans = {Chem.CanonSmiles(s) for s in ("O[C@H]1[C@H](O)CCC1", "O[C@@H]1[C@@H](O)CCC1")}
    assert {s for s, in kit.reaction_outcomes("C1CC2OC2C1", "epoxide hydrolysis")["outcomes"]} == trans
    assert kit.reaction_outcomes("CC1OC1C", "epoxide hydrolysis")["outcomes"] == [("CC(O)C(C)O",)]
    products = kit.reaction_outcomes("CC#CCCC", "internal alkyne hydrobromination")["outcomes"]
    assert len(products) == 4 and all("/" in s for s, in products)
    assert len(kit.reaction_outcomes("CC(C)=O", "Wittig ethylidenation")["outcomes"]) == 1
    assert {s for s, in kit.reaction_outcomes("CC=O", "Wittig ethylidenation")["outcomes"]} == {
        "CC=CC", "C/C=C/C", "C/C=C\\C"}
