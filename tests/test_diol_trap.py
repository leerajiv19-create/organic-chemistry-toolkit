"""Direct checks for the conditional acid endpoint, outside shared dispatch."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _diol_trap as trap
from organic_chemistry_toolkit._independent_review import _inventory


def _rows(m, faces=True):
    notes = []
    rows = [SimpleNamespace(**r) for r in trap._predict(m, "water", 20, notes, faces)]
    for row in rows:
        assert "equilibrium" in " ".join(notes)
        assert row.priority == row.within == 0
        target, mechanism, _ = trap._endpoint(m, row, "OsO4")
        assert mechanism == row.mechanism and Chem.MolToSmiles(target) == row.products[0]
        inputs = [m, Chem.MolFromSmiles(row.changes["net_inputs"])]
        extras = [Chem.MolFromSmiles(s) for s in row.changes["coproducts"]]
        assert _inventory(inputs) == _inventory([target, *extras])
    return rows


@pytest.mark.parametrize("source,product,size", [
    ("CC(=O)CCCC=C", "CC12CCCC(O1)CO2", 6),
    ("C=CCCC(=O)CC", "CCC12CCC(O1)CO2", 5),
    ("O=C(c1ccccc1)CCCC=C", "c1ccccc1C12CCCC(O1)CO2", 6),
    ("CC(=O)CC(C)CC=C", "CC12CC(C)CC(O1)CO2", 6),
])
def test_connectivity_and_ring_sizes(source, product, size):
    m = Chem.MolFromSmiles(source)
    row, = _rows(m, False)
    assert row.products == (Chem.CanonSmiles(product),)
    assert row.changes["ring_sizes"] == (5, size)
    ketal = Chem.MolFromSmiles(row.products[0])
    assert sorted(map(len, ketal.GetRingInfo().AtomRings()))[:2] == [5, size]
    assert len(_rows(m)) == 2


@pytest.mark.parametrize("source,tail", [
    ("CC(=O)CCCC=C", "CO2"),
    ("CC(=O)CCC/C=C/C", "[C@@H](O2)C"),
    ("CC(=O)CCC/C=C\\C", "[C@H](O2)C"),
    ("C/C=C/CCCC(C)=O", "[C@@H](O2)C"),
])
def test_bridge_and_syn_retention(source, tail):
    m = Chem.MolFromSmiles(source)
    first = Chem.MolFromSmiles("C[C@]12CCC[C@H](O1)" + tail)
    mirror = Chem.Mol(first)
    for atom in mirror.GetAtoms():
        atom.InvertChirality()
    expected = {Chem.MolToSmiles(first), Chem.MolToSmiles(mirror)}
    for mol in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        assert {r.products[0] for r in _rows(mol)} == expected


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_center(tag):
    prefix = f"CC[C{tag}H](C)C"
    rows = _rows(Chem.MolFromSmiles(prefix + "C(=O)CCC=C"))
    assert {r.products[0] for r in rows} == {
        Chem.CanonSmiles(prefix + f"[C{t}]12CC[C{t}H](O1)CO2") for t in ("@", "@@")}


def test_unspecified_geometry_and_invalid_claims():
    m = Chem.MolFromSmiles("CC(=O)CCCC=CC")
    row, = _rows(m)
    assert "@" not in row.products[0]
    assert trap._endpoint(m, row, "KMnO4")[0] is None
    assert trap._endpoint(m, row, "OsO4 then base")[0] is None
    row.sites = {}
    assert trap._endpoint(m, row, "OsO4")[0] is None
    m = Chem.MolFromSmiles("CC(=O)CCC/C=C/C")
    row = _rows(m)[0]
    for wrong in ("C[C@@]12CCC[C@H](O1)[C@@H](O2)C", "C[C@]12CCC[C@H](O1)[C@H](O2)C"):
        row.products = (Chem.CanonSmiles(wrong),)
        assert trap._endpoint(m, row, "OsO4")[0] is None


@pytest.mark.parametrize("source", [
    "CC(=O)CC=C", "CC(=O)CCCCC=C", "O=CCCCC=C", "COC(=O)CCCC=C",
    "CC(=O)CCC1=CCCC1", "CC(=O)C1CCC1C=C", "CC(=O)CCC=C.C", "CC(=O)CCC=C.O",
    "CC(=O)CC(C=C)C=C", "CC(=O)CC(=O)CCC=C", "CC(=O)CCC=C=C", "CC(=O)CCC(C)=C",
    "CC(=O)CCC=C[CH2+]", "CC(=O)CCC[13CH]=C", "CC(=O)CCCCC", "CC(=O)CC(O)CO",
])
def test_outside_scope(source):
    assert not _rows(Chem.MolFromSmiles(source))
