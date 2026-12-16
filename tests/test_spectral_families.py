import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize("formula,count", [
    ("C2H4BrCl", 2), ("C3H9N", 4), ("C6H6", 1), ("C8H10", 4), ("C12H10", 1),
])
def test_constitutional_isomers(formula, count):
    result = octk.solve_spectra(formula, ir=[2950])
    assert result["searched"] == count and not result["rejected"]


def test_merged_and_resolved_aromatic_protons():
    side = [(2.3, "s", 3)]
    merged = octk.solve_spectra("C7H8", side + [(7.2, "m", 5)])
    assert merged["status"] == "best fit"
    assert len(merged["assignments"].query("environment == 'aromatic envelope'").iloc[0].atoms) == 5
    split = octk.solve_spectra("C7H8", side + [(7.1, "m", 2), (7.2, "m", 2), (7.3, "m", 1)])
    assert split["status"] == "best fit" and len(split["assignments"]) == 4
    assert octk.solve_spectra("C7H8", side + [(7.2, "m", 4)])["status"] == "conflicts"


def test_two_ring_unknown_with_no_candidates():
    fit = octk.solve_spectra("C15H14O", [(2.1, "t", 2), (2.4, "t", 2), (7.5, "m", 10)])
    assert fit["leaders"] == ["O=C(CCc1ccccc1)c1ccccc1"]
    assert "2 separate benzene" in fit["scope"] and fit["searched"] > 100


@pytest.mark.parametrize("smiles,kind,mass", [
    ("COCCC", "oxonium", 45), ("CCN(C)C", "iminium", 58),
    ("CC(=O)CC", "acylium", 43), ("CCBr", "halogen loss", 29),
])
def test_fragment_composition(smiles, kind, mass):
    fragments = octk.mass_spec(smiles, fragments=True)["fragments"]
    assert mass in set(fragments[fragments.pathway == kind].nominal_mz)
    for row in fragments.itertuples():
        pair = Chem.MolFromSmiles(row.ion + "." + row.radical_loss)
        assert Chem.GetFormalCharge(pair) == 1 and Descriptors.NumRadicalElectrons(pair) == 1
        assert Descriptors.ExactMolWt(pair) + 0.00054858 == pytest.approx(
            Descriptors.ExactMolWt(Chem.MolFromSmiles(smiles)), abs=1e-6
        )


def test_fragment_limits():
    assert octk.mass_spec("CCO", fragments=True)["neutral_losses"] == {"M−18 (water)": 28}
    for s in ["[Na+].[Cl-]", "C1CCCCC1", "[13CH3]CC"]:
        assert octk.mass_spec(s, fragments=True)["fragments"].empty


@pytest.mark.parametrize("smiles,expected", [
    ("[CH+]1C=C1", "aromatic"), ("C1=CC=C1", "antiaromatic"),
    ("C1=CC=CC=CC=CC=C1", "nonaromatic"), ("C1=CCC=C1", "nonaromatic"),
    ("c1ccc2ccccc2c1", "aromatic"), ("c1ccc2c(c1)CCC2", "unresolved"),
])
def test_ring_model(smiles, expected):
    assert octk.aromaticity(smiles, return_details=True)["classification"] == expected


def test_comparison_sites_and_speciation():
    acids = ["CC", "CCC#N", "CCC(C)=O", "CCC=O", "CCC(=O)CC(C)=O"]
    ranking = octk.compare_acidity(acids)
    assert ranking.compound.drop_duplicates().tolist() == acids[::-1]
    assert len(octk.protonation_states("CCCCCCCCCC")) == 1
    assert octk.compare_acidity(["CN", "C[NH3+]", "C1C=[NH+]c2ccccc21"]).iloc[0].atom == 0
    assert octk.compare_acidity(["CN", "C[NH3+]", "C1C=[NH+]c2ccccc21"]).iloc[0].compound == "C1C=[NH+]c2ccccc21"
