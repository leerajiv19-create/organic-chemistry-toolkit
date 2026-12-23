"""Offline reagent labels, partner identity and independent net products."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction, reaction_outcomes, retrosynthesis
from organic_chemistry_toolkit._additional_paths import _special
from organic_chemistry_toolkit._reagent_interpreter import _interpret


def _canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize("start,expected", [
    ("CCC[C@H](C)[C@@H](O)CC", "CCC[C@H](C)[C@H](Cl)CC"),
    ("CCC[C@@H](C)[C@H](O)CC", "CCC[C@@H](C)[C@@H](Cl)CC"),
    ("CC(O)CC", "CC(Cl)CC"),
    ("C[C@H](O)CC", "C[C@@H](Cl)CC"),
])
def test_chloride_named_template_matches_backside_path_and_reverse(start, expected):
    target = _canonical(expected)
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 6, randomSeed=79):
        groups = reaction_outcomes(drawing, "alcohol to chloride")["outcomes"]
        assert groups == [(target,)]
        assert groups == predict_reaction(drawing, "SOCl2/pyridine")["candidates"].products.tolist()
    cut, = [r for r in retrosynthesis(target, return_details=True)
            if r["forward_reaction"] == "alcohol to chloride"]
    assert cut["precursors"] == (_canonical(start),) and cut["forward_status"] == "exact_match"


def test_no_tertiary_backside_chlorination():
    assert not reaction_outcomes("CC[C@](C)(O)CCC", "alcohol to chloride")["outcomes"]
    assert not any(r["forward_reaction"] == "alcohol to chloride"
                   for r in retrosynthesis("CC[C@@](C)(Cl)CCC", return_details=True))


@pytest.mark.parametrize("label,key,medium", [
    ("CH₃ONa", "NaOMe", ""),
    ("NaOCH3/CH3OH", "NaOMe", "MeOH"),
    ("potassium ethoxide in ethanol", "NaOEt", "EtOH"),
    ("KOC(CH3)3", "KOtBu", ""),
    ("CH3COOK", "NaOAc", ""),
    ("potassium azide in dimethylformamide", "NaN3", "DMF"),
    ("phosphorus tribromide", "PBr3", ""),
    ("[BH4-].[Na+]", "NaBH4", ""),
    ("[Li+].[AlH4-]", "LiAlH4", ""),
    ("ozone then dimethyl sulfide", "O3/Me2S", ""),
])
def test_whole_labels(label, key, medium):
    assert _interpret(label, None, "")[:3] == (key, None, medium)


@pytest.mark.parametrize("label", [
    "H2SO4", "phosphoric acid", "O3", "CH3MgBr then", "EtMgBr + MeMgBr",
    "NaOCH3 extra", "LiOEt", "C4H9Li", "KOC3H7", "NaN3 in water plus catalyst",
    "[K+].[BH4-]", "[Li+].[AlH4-] extra", "[13CH3][Mg]Br",
])
def test_no_missing_conditions_or_ambiguous_identity(label):
    assert _interpret(label, None, "") == (label, None, "", [])


@pytest.mark.parametrize("label,key,partner", [
    ("1) CH3MgBr, 2) H3O+", "Grignard", "C[Mg]Br"),
    ("phenylmagnesium chloride", "Grignard", "Cl[Mg]c1ccccc1"),
    ("CH3CH2MgI", "Grignard", "CC[Mg]I"),
    ("Br[Mg]CC", "Grignard", "CC[Mg]Br"),
    ("n-butyllithium", "RLi", "CCCC[Li]"),
    ("(C2H5)2CuLi", "Gilman", "CC[Cu-]CC"),
    ("ethylamine/H+", "primary amine/H+", "CCN"),
    ("Me2NH/H+", "secondary amine/H+", "CNC"),
])
def test_identity_even_when_second_is_supplied(label, key, partner):
    resolved, structure, _, notes = _interpret(label, partner, "")
    assert resolved == key and _canonical(structure) == _canonical(partner)
    assert notes


@pytest.mark.parametrize("reagent,second,solvent", [
    ("EtMgBr", "MeMgBr", ""), ("MeMgBr", "C[Mg]Cl", ""),
    ("Grignard", "MeLi", ""), ("MeMgBr", "C[Mg]Br trailing text", ""),
    ("PhMgCl", "Cl[Mg][13c]1ccccc1", ""), ("NaOMe in ethanol", None, "water"),
])
def test_conflicts_are_not_overwritten(reagent, second, solvent):
    with pytest.raises(ValueError, match="Conflicting"):
        _interpret(reagent, second, solvent)


@pytest.mark.parametrize("substrate,key,expected", [
    ("CCCO", "DMP", {"CCC=O"}),
    ("CC(O)C", "Swern", {"CC(C)=O"}),
    ("CC(=O)O", "SOCl2", {"CC(=O)Cl"}),
    ("C[C@H](O)CC", "SOCl2", {"CC(Cl)CC"}),
    ("C[C@H](O)CC", "SOCl2/pyridine", {"C[C@@H](Cl)CC"}),
    ("CCC(=O)N", "SOCl2/heat", {"CCC#N"}),
    ("OC1CCCCC1", "H2SO4/heat", {"C1=CCCCC1"}),
    ("CC(O)CC", "H3PO4/heat", {"C=CCC", "CC=CC"}),
])
def test_net_events(substrate, key, expected):
    rows = _special(key, Chem.MolFromSmiles(substrate), "", None, [], None)
    assert {row["products"] for row in rows} == {(_canonical(s),) for s in expected}
    assert all(row["changes"] and row["within"] == row["priority"] == 0 for row in rows)


@pytest.mark.parametrize("substrate,key,medium,temp", [
    ("CC(C)(C)O", "DMP", "", None), ("OCCO", "DMP", "", None),
    ("CCO", "DMP", "water", None), ("CCO", "Swern", "", 20),
    ("CCO", "SOCl2", "meoh", None), ("CC(C)(C)O", "SOCl2/pyridine", "", None),
    ("CC(=O)NC", "SOCl2/heat", "", None), ("CCO", "H2SO4/heat", "", 0),
    ("CC(C)(C)CO", "H2SO4/heat", "", None), ("OC1CC1", "H3PO4/heat", "", None),
])
def test_scope_exclusions(substrate, key, medium, temp):
    assert _special(key, Chem.MolFromSmiles(substrate), medium, temp, [], None) == []


def test_prediction_audits_resolved_partner():
    report = predict_reaction("CC=O", "ethylmagnesium bromide", solvent="THF")
    assert report["candidates"].products.tolist() == [(_canonical("CC(O)CC"),)]
    assert any("Input 2" in site for site in report["audit"]["sites"])
    assert "C" not in report["audit"]["paths"][0]["delta"]


@pytest.mark.parametrize("salt,product", [
    ("sodium n-butoxide", "CCOCCCC"),
    ("potassium isopropoxide", "CC(C)OCC"),
    ("CH3CH2SK", "CCSCC"),
])
def test_salt_preserves_the_entire_donor(salt, product):
    report = predict_reaction("CCBr", salt)
    assert (_canonical(product),) in report["candidates"].products.tolist()
    assert any("counterion" in note for note in report["notes"])


def test_dehydration_never_promotes_a_filtered_candidate():
    report = predict_reaction("CC(O)CC", "sulfuric acid, heat", product_formula="C4H8")
    assert len(report["candidates"]) == 2
    assert not report["favored"]
    assert set(report["candidates"]["rank"]) == {"unranked"}
