"""Exact workup products from the local F13 key and scope controls."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit.prediction import predict_reaction


_HG = "Hg(OAc)2 then NaBH4"


def _products(substrate, reagent, solvent=""):
    report = predict_reaction(substrate, reagent, solvent=solvent)
    assert report["status"] == "unranked"
    assert not report["favored_groups"]
    return {s for s, in report["candidates"].products}


@pytest.mark.parametrize("substrate,reagent,medium,expected", [
    ("CC1=CCCCC1", "BD3", "THF", ("C[C@]1([2H])[C@@H](O)CCCC1", "C[C@@]1([2H])[C@H](O)CCCC1")),
    (r"C/C=C\C", _HG, "THF", ("C[C@H](O)CC", "C[C@@H](O)CC")),
    ("CC(C)CC[Mg]Br", "D2O", "", ("CC(C)CC[2H]",)),
    ("CC=C", "BD3", "", ("C[C@H]([2H])CO", "C[C@@H]([2H])CO")),
    ("CC=C", _HG, "water", ("CC(O)C",)),
    ("Cl[Mg]CC", "D2O", "ether", ("CC[2H]",)),
])
def test_workup_products(substrate, reagent, medium, expected):
    assert _products(substrate, reagent, medium) == {
        Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in expected}


def test_syn_addition_depends_on_input_geometry():
    trans = _products("C/C=C/C", "BD3")
    cis = _products(r"C/C=C\C", "BD3")
    assert len(trans) == len(cis) == 2
    assert trans.isdisjoint(cis)
    assert _products("C/C=C/C", _HG) == _products(r"C/C=C\C", _HG)


@pytest.mark.parametrize("substrate,reagent,medium", [
    ("CC=CC", "BD3", ""), ("C=C", "BD3", "water"), ("C=CC=C", "BD3", ""),
    ("CC#C", _HG, ""), ("C=CCO", _HG, ""), ("C=C", _HG, "MeOH"),
    ("CCBr", "D2O", ""), ("CC[Mg]I", "D2O", "water"), ("OCC[Mg]Br", "D2O", ""),
    ("CC(C)[Mg]Cl", "D2O", ""), ("CC[Mg]Br.C", "D2O", ""),
])
def test_workup_scope(substrate, reagent, medium):
    assert predict_reaction(substrate, reagent, solvent=medium)["status"] == "no prediction"


@pytest.mark.parametrize("substrate,reagent,formula,unlabelled", [
    ("CC1=CCCCC1", "BD3", "C7H13DO", "C7H14O"),
    ("CC(C)CC[Mg]Br", "D2O", "C5H11D", "C5H12"),
])
def test_deuterium_is_distinct_in_formula_filters(substrate, reagent, formula, unlabelled):
    result = predict_reaction(substrate, reagent, product_formula=formula)
    assert set(result["candidates"].formula) == {(formula,)}
    assert all("carbon-bound D confirmed" in note and "skeleton retained" in note
               for note in result["candidates"].verification)
    assert predict_reaction(substrate, reagent, product_formula=unlabelled)["candidates"].empty


def test_isotope_check_rejects_plain_h_or_oxygen_bound_d():
    from organic_chemistry_toolkit._product_review import _review
    rows = [dict(template="alkene hydration with BD3 oxidation", products=(s,))
            for s in ("CCO", "CCO[2H]", "[2H]CCO")]
    accepted, rejected = _review(Chem.MolFromSmiles("C=C"), rows, "", "BD3")
    assert [r["products"] for r in accepted] == [("[2H]CCO",)]
    assert len(rejected) == 2 and all("carbon-bound deuterium" in r["reason"] for r in rejected)
