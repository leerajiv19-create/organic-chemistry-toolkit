import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._carbonyl_flow import _carbonyl_path


@pytest.mark.parametrize("ester,label,partner,ketone,alcohol,leaving", [
    ("CCCOC(=O)c1ccccc1", "1. 2 eq. CH3CH2MgBr 2. H3O+", "CC[Mg]Br",
     "CCC(=O)c1ccccc1", "CCC(O)(CC)c1ccccc1", "CCCO"),
    ("CCOC(=O)CC", "(i) two equivalents of methylmagnesium iodide, THF (ii) water",
     "C[Mg]I", "CCC(C)=O", "CCC(C)(C)O", "CCO"),
    ("CC(=O)OC", "PhMgCl (2.0 equiv.) in ether then aqueous work-up",
     "c1ccccc1[Mg]Cl", "CC(=O)c1ccccc1", "CC(O)(c1ccccc1)c1ccccc1", "CO"),
    ("COC(=O)CC", "EtMgBr 2 eqs then hydronium", "CC[Mg]Br",
     "CCC(=O)CC", "CCC(O)(CC)CC", "CO"),
])
def test_double_addition_replay(ester, label, partner, ketone, alcohol, leaving):
    report = predict_reaction(ester, label, enumerate_faces=True)
    row, = report["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles(alcohol),)
    assert row.changes["ketone"] == Chem.CanonSmiles(ketone)
    assert any("two equivalents" in note for note in report["notes"])
    review, = report["audit"]["independent"]
    assert review["atoms"] == review["charge"] == review["mechanism"] == "pass"
    steps = generate_mechanism(ester, label, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass"] * 5
    assert steps.charge.tolist() == [2] * 5 and steps.electrons.nunique() == 1
    assert steps.before.tolist()[1:] == steps.after.tolist()[:-1]
    salt = partner[partner.index("[Mg]"):].replace("[Mg]", "[Mg+]")
    assert Chem.CanonSmiles(steps.before.iloc[0]) == Chem.CanonSmiles(
        f"{ester}.{partner}.{partner}.[OH3+].[OH3+]")
    assert Chem.CanonSmiles(steps.after.iloc[-1]) == Chem.CanonSmiles(
        f"{alcohol}.{leaving}.{salt}.{salt}.O.O")
    bad = row._replace(sites={**row.sites, 2: row.sites[3]})
    with pytest.raises(ValueError):
        _carbonyl_path(Chem.MolFromSmiles(ester), "Grignard", bad, Chem.MolFromSmiles(partner))


@pytest.mark.parametrize("label", [
    "1 eq. EtMgBr then water", "2.5 equiv EtMgBr then H3O+", "3 equivalents EtMgBr then H3O+",
    "2 eq EtMgBr", "H3O+ then 2 eq EtMgBr", "2 eq EtMgBr, water then H3O+",
    "2 eq EtMgBr, MeMgCl then water", "2 eq EtMgBr then H3O+ then NaOH",
])
def test_wrong_extent_order_or_components(label):
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction("CC(=O)OC", label)


@pytest.mark.parametrize("substrate", ["CC(C)=O", "COC(=O)OC", "OCC(=O)OC", "COC(=O)CC(=O)OC"])
def test_no_fallback_to_unrelated_donor_counts(substrate):
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction(substrate, "2 eq EtMgBr then water")


def test_explicit_conditions():
    label = "2 equiv. C2H5MgBr in ether then H3O+"
    with pytest.raises(ValueError, match="Conflicting second"):
        predict_reaction("CC(=O)OC", label, second="CC[Mg]Cl")
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("CC(=O)OC", label, solvent="water")
    assert predict_reaction("CC(=O)OC", "2 eq EtMgBr then water", solvent="water")["candidates"].empty
