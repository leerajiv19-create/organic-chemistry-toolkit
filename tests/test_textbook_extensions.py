import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("formula,examples", [
    ("C3H4", ["CC#C", "C=C=C", "C1=CC1"]),
    ("C4H6O2", ["O=C1OCCC1", "CC(=O)C(C)=O", "OCC#CCO", "C=CC(=O)OC"]),
])
def test_two_unsaturations(formula, examples):
    result = kit.solve_spectra(formula, ir=[1700], top=100)
    assert not result["rejected"]
    if formula == "C3H4":
        assert result["searched"] == 3
    from organic_chemistry_toolkit.structure_search import _enumerate
    pool, _ = _enumerate(kit.formula_analysis(formula))
    assert set(map(Chem.CanonSmiles, examples)) <= pool
    assert not any(Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("OO")) for s in pool)


def test_ir_ring_strain_and_shortlist():
    fit = kit.solve_spectra("C4H6O2", c_nmr=[178, 86, 40, 27], ir=[1770])
    assert fit["leaders"] == ["O=C1CCCO1"]
    assert not kit.ir_compare([1770], "CC1CC(=O)O1")["unassigned"].empty
    assert not kit.ir_compare([1820], "CC1CC(=O)O1")["consistent"].empty
    with pytest.raises(ValueError):
        kit.solve_spectra("C7H12", ir=[1700])


@pytest.mark.parametrize("substrate,reagent,product", [
    ("CC(=O)c1ccccc1", "NaBH4", "CC(O)c1ccccc1"),
    ("O=CC1CCCCC1", "LiAlH4", "OCC1CCCCC1"),
])
def test_hydride_ledger(substrate, reagent, product):
    steps = kit.generate_mechanism(substrate, reagent, show=False)["steps"]
    assert len(steps) == 2 and steps.verified.all()
    assert steps.charge.tolist() == [-1, -1] and steps.electrons.nunique() == 1
    assert steps.after.iloc[0] == steps.before.iloc[1]
    assert Chem.CanonSmiles(product) in Chem.CanonSmiles(steps.after.iloc[-1]).split(".")
    ester = kit.generate_mechanism("CC(=O)OC", reagent, show=False)["steps"]
    if reagent == "NaBH4":
        assert ester.empty
    else:
        assert len(ester) == 5 and ester.independent_electrons.eq("pass").all()
        assert {"CCO", "CO"} <= set(Chem.CanonSmiles(ester.after.iloc[-1]).split("."))


def test_polar_addition_ties_and_competition():
    assert kit.predict_reaction("C/C=C/c1ccccc1", "HBr")["favored"] == ("CCC(Br)c1ccccc1",)
    for s in ["CC=CCC", "c1ccccc1C=Cc1ccccc1", "C=CC(C)C"]:
        assert kit.predict_reaction(s, "HCl")["favored"] is None
    result = kit.predict_reaction("CC[C@@H](O)C", "HBr")
    assert result["candidates"].products.tolist() == [("CCC(C)Br",)]
    assert result["favored"] is None
    assert kit.predict_reaction("Oc1ccccc1", "HBr")["candidates"].empty


def test_one_equivalent_alkyne_addition():
    assert kit.predict_reaction("C#CCC", "HBr")["candidates"].products.tolist() == [("C=C(Br)CC",)]
    result = kit.predict_reaction("CCC#CC", "HBr")
    assert set(result["candidates"].products) == {("CC=C(Br)CC",), ("CCC=C(C)Br",)}
    explicit = kit.predict_reaction("CCC#CC", "HBr", enumerate_faces=True)
    assert len(set(explicit["candidates"].products)) == 4
    assert all("/" in s for s, in explicit["candidates"].products)
    assert not result["favored_groups"]
    assert kit.predict_reaction("CC#N", "HBr")["candidates"].empty
