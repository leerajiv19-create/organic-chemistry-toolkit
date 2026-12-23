import pytest
from rdkit import Chem

from organic_chemistry_toolkit import planning
from organic_chemistry_toolkit._aromatic_preference import _refine_eas_scores
from organic_chemistry_toolkit.reactions import _eas_site_scores


@pytest.mark.parametrize("smiles,preferred", [
    ("Oc1cc(Br)ccc1", {5, 7}),
    ("Oc1cc([N+](=O)[O-])ccc1", {7, 9}),
    ("Clc1cc(Cl)ccc1", {5, 7}),
    ("Oc1c(Cl)cc(Br)cc1", {8}),
    ("Cc1c(Br)ccc(Cl)c1", {5}),
])
def test_open_directed_sites(smiles, preferred):
    mol = Chem.MolFromSmiles(smiles)
    for order in (list(range(mol.GetNumAtoms())), list(reversed(range(mol.GetNumAtoms())))):
        reordered = Chem.RenumberAtoms(mol, order)
        scores, _ = _eas_site_scores(reordered)
        assert {order[i] for i in scores} == {
            a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic() and a.GetTotalNumHs()
        }
        assert {order[i] for i, value in scores.items() if value > 0} == preferred


@pytest.mark.parametrize("smiles", [
    "Cc1cc(C)cc(C)c1", "Fc1cc(F)ccc1", "Oc1cc(C#N)ccc1",
    "Oc1cc(Cl)ccc1.O", "Oc1cc(Cl)cc2ccccc12",
])
def test_no_open_competitor_or_out_of_scope(smiles):
    mol = Chem.MolFromSmiles(smiles)
    scores = {a.GetIdx(): float(a.GetIdx()) for a in mol.GetAtoms()
              if a.GetIsAromatic() and a.GetTotalNumHs()}
    assert _refine_eas_scores(mol, scores) == scores


def test_sulfonation_preserves_both_alternatives():
    result = planning.reaction_outcomes("Clc1cccc(Cl)c1", "aromatic sulfonation")
    preferred = (Chem.CanonSmiles("O=S(=O)(O)c1ccc(Cl)cc1Cl"),)
    assert result["major_outcomes"] == [preferred]
    assert set(result["outcomes"]) == {
        preferred,
        (Chem.CanonSmiles("O=S(=O)(O)c1c(Cl)cccc1Cl"),),
        (Chem.CanonSmiles("O=S(=O)(O)c1cc(Cl)cc(Cl)c1"),),
    }
