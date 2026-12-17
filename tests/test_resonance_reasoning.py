import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit._resonance_reasoning import _resonance_reasoning


@pytest.mark.parametrize("start, shifted, flow, rationale", [
    ("CC(N)=O", "CC(=[NH2+])[O-]", "lone pair on atom 2", "drawing 1"),
    ("CC([O-])=[N+](C)C", "CC(=O)N(C)C", "1=3 pi pair onto atom 3", "neutral amide (drawing 2)"),
    ("CC(=O)[O-]", "CC([O-])=O", "3=1", "equivalent"),
    ("C[N+](=O)[O-]", "C[N+]([O-])=O", "1=2 pi pair onto atom 2", "equivalent"),
    ("[CH2-]C(C)=O", "C=C(C)[O-]", "0=1", "O- form (drawing 2)"),
    ("C=C(C)[O-]", "[CH2-]C(C)=O", "1=0 pi pair onto atom 0", "O- form (drawing 1)"),
    ("[CH2+]C=C", "C=C[CH2+]", "Move the 1=2 pi pair", "equivalent"),
    ("C=C[CH2-]", "[CH2-]C=C", "lone pair on 2", "equivalent"),
    ("[CH2+]C=CC", "C=C[CH+]C", "positive charge shifts to atom 2", "drawing 2 is favored"),
    ("[CH2-]C=CC", "C=C[CH-]C", "1=2 pi pair onto atom 2", "drawing 1 is favored"),
])
def test_indexed_contributors(start, shifted, flow, rationale):
    mol = Chem.MolFromSmiles(start)
    expected = Chem.MolFromSmiles(shifted)
    # Distinguish equivalent termini even when canonical SMILES would collapse them.
    for structure in (mol, expected):
        for atom in structure.GetAtoms():
            atom.SetAtomMapNum(10 + atom.GetIdx())
    before = Chem.MolToSmiles(mol)
    text, (first, second) = _resonance_reasoning(mol)
    assert flow in text and rationale in text
    assert first is not mol and second is not mol
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(first) == before
    assert Chem.MolToSmiles(second) == Chem.MolToSmiles(expected)
    for form in (first, second):
        assert CalcMolFormula(form) == CalcMolFormula(mol)
        assert Chem.GetFormalCharge(form) == Chem.GetFormalCharge(mol)
        assert all(atom.GetAtomMapNum() == 10 + atom.GetIdx() for atom in form.GetAtoms())


def test_preserves_remote_stereo_isotopes_and_explicit_hydrogens():
    mol = Chem.AddHs(Chem.MolFromSmiles("F/C=C/[C@H](Cl)[13CH2]C(=O)N"))
    expected = Chem.AddHs(Chem.MolFromSmiles("F/C=C/[C@H](Cl)[13CH2]C([O-])=[NH2+]"))
    _, (_, shifted) = _resonance_reasoning(mol)
    assert Chem.MolToSmiles(shifted) == Chem.MolToSmiles(expected)
    assert [a.GetIsotope() for a in shifted.GetAtoms()] == [a.GetIsotope() for a in mol.GetAtoms()]


@pytest.mark.parametrize("smiles", [
    "CC=O", "CC(=O)O", "CC(=O)OC", "c1ccccc1", "[CH2]C=C", "N=C=O",
    "NC(=O)N", "CC(=O)NC(C)=O", "O=C([O-])C(=O)[O-]", "C=C[CH-]C=C",
    "C/C=C/[O-]", "C/C=C/[CH2+]", "CC(=O)[18O-]", "CC(=O)[O-].[Na+]",
    "CO[N+](=O)[O-]", "COC(=O)N", "CC(=O)[CH-]C(C)=O",
])
def test_declines_ambiguous_or_unsupported_systems(smiles):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    assert _resonance_reasoning(mol) is None
