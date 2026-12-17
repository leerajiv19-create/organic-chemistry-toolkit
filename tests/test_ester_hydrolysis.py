import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit._ester_hydrolysis import _saponify


def test_exam_11a_complete_diester_balance():
    substrate = Chem.MolFromSmiles("CCCC(=O)OCCOC(=O)CCC")
    products = _saponify(substrate)
    assert products == ("CCCC(=O)[O-]", "CCCC(=O)[O-]", "OCCO", "[Na+]", "[Na+]")
    assert CalcMolFormula(Chem.MolFromSmiles(".".join(products))) == "C10H20Na2O6"


_PALMITOYL = "C" * 16 + "(=O)"
_TRIPALMITIN = _PALMITOYL + "OCC(OC(=O)" + "C" * 15 + ")COC(=O)" + "C" * 15


@pytest.mark.parametrize(("substrate", "expected"), [
    ("CCC(=O)OC", ["CCC(=O)[O-]", "CO", "[Na+]"]),
    (_TRIPALMITIN, ["OCC(O)CO"] + ["[Na+]", _PALMITOYL + "[O-]"] * 3),
    ("CCOC(=O)c1ccccc1", ["CCO", "O=C([O-])c1ccccc1", "[Na+]"]),
    ("COC(=O)CCC(=O)OC", ["CO", "CO", "[O-]C(=O)CCC(=O)[O-]", "[Na+]", "[Na+]"]),
    ("O=C1OCCC1", ["OCCCC(=O)[O-]", "[Na+]"]),
    ("COC=O", ["CO", "O=C[O-]", "[Na+]"]),
    ("CC(=O)[18O][C@H](C)CC", ["CC(=O)[O-]", "[18OH][C@H](C)CC", "[Na+]"]),
    ("CC[C@@H](C)CC(=O)OC", ["CC[C@@H](C)CC(=O)[O-]", "CO", "[Na+]"]),
    ("C/C=C/CCC(=O)OCC", ["C/C=C/CCC(=O)[O-]", "CCO", "[Na+]"]),
])
def test_complete_products(substrate, expected):
    mol = Chem.MolFromSmiles(substrate)
    products = _saponify(mol)
    assert products == tuple(sorted(map(Chem.CanonSmiles, expected)))
    reagents = substrate + ".[Na+].[OH-]" * expected.count("[Na+]")
    assert CalcMolFormula(Chem.MolFromSmiles(reagents)) == CalcMolFormula(
        Chem.MolFromSmiles(".".join(products))
    )


@pytest.mark.parametrize("substrate", [
    "CCO", "CC(=O)O", "CC(=O)OC(=O)C", "COC(=O)OC", "CC(=O)NC",
    "CC(=O)OCCBr", "Clc1ccc(C(=O)OC)cc1", "CC(=O)OCCO[Si](C)(C)C",
    "COC(=O)CC1OCCO1", "COC(=O)CCOCc1ccccc1", "COC(=O)CC1CO1",
    "CC(=O)OC(C)(C)C", "CC(=O)OCOC(C)=O", "CC(=O)Oc1ccccc1",
    "CC(=O)OC=C", "C=CC(=O)OC", "CC(=O)CC(=O)OC", "COC(=O)CC(=O)O",
    "COC(=O)CC(=O)OC(C)(C)C", "COC(=O)C.[Na+]", "[CH2]CC(=O)OC",
])
def test_abstain_instead_of_partial_or_competing_prediction(substrate):
    mol = Chem.MolFromSmiles(substrate)
    assert mol is not None
    assert _saponify(mol) == ()
