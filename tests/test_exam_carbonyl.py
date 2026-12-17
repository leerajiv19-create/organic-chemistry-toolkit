"""Independent reaction-template checks before prediction-layer enumeration."""

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit._exam_carbonyl import _register


def _products(substrate):
    rules = []
    _register(lambda name, smarts, conditions: rules.append(rdChemReactions.ReactionFromSmarts(smarts)))
    mol = Chem.MolFromSmiles(substrate)
    products = []
    for rule in rules:
        for product, in rule.RunReactants((mol,)):
            Chem.SanitizeMol(product)
            assert CalcMolFormula(product) == CalcMolFormula(mol)
            center, = [atom for atom in product.GetAtoms()
                       if atom.HasProp("old_mapno") and atom.GetIntProp("old_mapno") == 1]
            assert center.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
            assert sorted(a.GetSymbol() for a in center.GetNeighbors()) == ["C", "O", "O"]
            products.append(Chem.MolToSmiles(product))
    return products


@pytest.mark.parametrize("substrate, expected", [
    ("O=CCCCO", "OC1CCCO1"),
    ("O=CCCCCO", "OC1CCCCO1"),
    ("[18O]=CCCC[17OH]", "[18OH]C1CCC[17O]1"),
    ("O=CCC(C)CO", "OC1CC(C)CO1"),
])
def test_cyclic_hemiacetal(substrate, expected):
    assert _products(substrate) == [Chem.CanonSmiles(expected)]


def test_glucose_retains_four_centers_for_both_ring_sizes():
    glucose = "O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"
    assert sorted(_products(glucose)) == sorted(map(Chem.CanonSmiles, (
        "OC1[C@H](O)[C@@H](O)[C@H](O1)[C@H](O)CO",
        "OC1[C@H](O)[C@@H](O)[C@H](O)[C@H](O1)CO",
    )))


@pytest.mark.parametrize("substrate", [
    "O=CCCO", "O=CCCCCCO", "CC(=O)CC(C)(C)CO", "O=CCCCOC",
    "O=CCCC(=O)O", "O=CCCC.OCC", "OC(=O)CCCO",
])
def test_no_wrong_ring_size_carbonyl_or_nucleophile(substrate):
    assert _products(substrate) == []
