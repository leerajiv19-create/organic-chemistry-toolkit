import pytest
from rdkit import Chem

from organic_chemistry_toolkit._bridged_elimination import _bridged_products


@pytest.mark.parametrize("substrate", [
    "Br[C@H]1C[C@H]2CC[C@@H]1C2",  # CU Fall 2016, exam 3 Q2e
    "Br[C@@H]1C[C@@H]2CC[C@H]1C2",  # mirror
    "Br[C@@H]1C[C@H]2CC[C@@H]1C2",  # other leaving-group face
    "Cl[C@H]1[CH2][C@H]2CC[C@@H]1C2",
    "I[C@H]1C[C@H]2CC[C@@H]1C2",
])
def test_only_non_bridgehead_alkene_with_retained_cage(substrate):
    mol = Chem.MolFromSmiles(substrate)
    before = Chem.MolToSmiles(mol)
    expected = (Chem.CanonSmiles("C1=C[C@H]2CC[C@@H]1C2"),)
    assert _bridged_products(mol) == expected
    assert Chem.MolToSmiles(mol) == before
    assert _bridged_products(Chem.RenumberAtoms(mol, list(reversed(range(8))))) == expected


@pytest.mark.parametrize("substrate", [
    "BrC1CC2CCC1C2",  # unspecified cage
    "BrC1C[C@H]2CC[C@@H]1C2",  # unspecified halide face
    "Br[C@H]1C[C@H]2CC[C@H]1C2",  # impossible bridgeheads
    "BrC12CCC(CC1)C2",  # bridgehead halide
    "BrC1C2CCC1CC2",  # short bridge: both beta sites are bridgeheads
    "Br[C@H]1C[C@H]2CC[C@@H]1CC2",  # larger cage
    "Br[C@H]1C[C@H]2CC[C@@H]2C1",  # fused
    "Br[C@H]1C[C@H]2C=C[C@@H]1C2",
    "Br[C@H]1C(C)[C@H]2CC[C@@H]1C2",
    "Br[C@H]1[13CH2][C@H]2CC[C@@H]1C2",
    "F[C@H]1C[C@H]2CC[C@@H]1C2",
])
def test_unsupported_cage_or_leaving_group(substrate):
    assert _bridged_products(Chem.MolFromSmiles(substrate)) == ()
