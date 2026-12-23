"""Transfer controls for the two ordered nitrogen profiles."""

from collections import Counter
from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._nitrogen_stages import (
    _CURTIUS,
    _HOFMANN,
    _KEYS,
    _endpoint,
    _predict,
    _register,
)


def _inventory(*parts):
    mol = Chem.AddHs(Chem.MolFromSmiles(".".join(parts)))
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for a in mol.GetAtoms()), Chem.GetFormalCharge(mol)


def _rows(smiles, key, reverse=False):
    m = Chem.MolFromSmiles(smiles)
    if reverse:
        m = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    before = Chem.MolToSmiles(m)
    rows = [SimpleNamespace(**r) for r in _predict(m, key, "water", 90, [])]
    assert rows
    for row in rows:
        changes = row.changes
        assert changes["nitrogen_stages"] == key
        assert "onium_elimination" not in changes
        assert _inventory(smiles, changes["net_inputs"]) == _inventory(*row.products, *changes["coproducts"])
        graph, mechanism, note = _endpoint(m, row, key)
        assert graph and mechanism == row.mechanism, note
        assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(".".join(row.products))
    assert Chem.MolToSmiles(m) == before
    return rows


def test_examples_and_inventory_tampering():
    profiles = {}
    _register(lambda label, family, reason, limits, example, template:
              profiles.update({label.split("|")[0]: example}))
    assert profiles.keys() == _KEYS
    for key, smiles in profiles.items():
        m = Chem.MolFromSmiles(smiles)
        row = _rows(smiles, key)[0]
        for fragment in row.changes["coproducts"]:
            extras = tuple(s for s in row.changes["coproducts"] if s != fragment)
            bad = SimpleNamespace(**{**vars(row), "changes": dict(row.changes, coproducts=extras)})
            assert _endpoint(m, bad, key)[0] is None
        row.sites[1] = (0, 999)
        assert _endpoint(m, row, key)[0] is None


@pytest.mark.parametrize("reverse", [False, True])
def test_hofmann_anti_and_preference(reverse):
    rows = _rows("CC(N(C)C)CC", _HOFMANN, reverse)
    assert {r.products: r.within for r in rows} == {
        ("C=CCC", "CN(C)C"): 1, ("C/C=C/C", "CN(C)C"): 0, ("C/C=C\\C", "CN(C)C"): 0}
    rows = _rows("C[C@H](N(C)C)[C@@H](C)CC", _HOFMANN, reverse)
    assert {r.products for r in rows} == {
        ("C=C[C@@H](C)CC", "CN(C)C"), ("C/C=C(\\C)CC", "CN(C)C")}


def test_hofmann_ties_symmetry_and_tethered_amine():
    rows = _rows("CCCN(C)CCCC", _HOFMANN)
    assert {r.products for r in rows} == {("C=CC", "CCCCN(C)C"), ("C=CCC", "CCCN(C)C")}
    assert not any(r.within for r in rows)
    row, = _rows("CCN(CC)CC", _HOFMANN)
    assert row.products == ("C=C", "CCN(C)CC")
    row.products = ("C=C",)
    assert _endpoint(Chem.MolFromSmiles("CCN(CC)CC"), row, _HOFMANN)[0] is None
    opened, = _rows("CN1CCCC1", _HOFMANN)
    assert opened.products == ("C=CCCN(C)C",)


@pytest.mark.parametrize("smiles, expected", [
    ("CC[C@H](C)C(=O)Cl", "CC[C@H](C)N"),
    ("ClC(=O)[C@@H](C)CC", "CC[C@H](C)N"),
    ("CC[C@@H](C)C(=O)Cl", "CC[C@@H](C)N"),
    ("CCC(C)C(=O)Cl", "CCC(C)N"),
    ("C/C=C/C[C@H](C)C(=O)Cl", "C/C=C/C[C@H](C)N"),
    ("O=C(Cl)c1ccccc1", "Nc1ccccc1"),
])
def test_curtius_retention(smiles, expected):
    for reverse in (False, True):
        row, = _rows(smiles, _CURTIUS, reverse)
        assert row.products == (Chem.CanonSmiles(expected),)


@pytest.mark.parametrize("smiles,key", [
    ("CN(C)C", _HOFMANN), ("CCNC", _HOFMANN), ("CC[N+](C)(C)C", _HOFMANN),
    ("CC(=O)N(C)C", _HOFMANN), ("CC(=O)O", _CURTIUS), ("O=C(Cl)Cl", _CURTIUS),
    ("ClC(=O)CCC(=O)Cl", _CURTIUS), ("OC(C)C(=O)Cl", _CURTIUS),
    ("C/C=C/C(=O)Cl", _CURTIUS),
])
def test_excluded_sites(smiles, key):
    assert not _predict(Chem.MolFromSmiles(smiles), key, "", None, [])


def test_require_aqueous_heat_and_warn_about_alcohol_trap():
    for smiles, key in [("CCN(C)C", _HOFMANN), ("CC(=O)Cl", _CURTIUS)]:
        m = Chem.MolFromSmiles(smiles)
        notes = []
        assert not _predict(m, key, "water", 20, [])
        assert not _predict(m, key, "meoh", 60, notes)
        if key == _CURTIUS:
            assert "carbamate" in " ".join(notes)
