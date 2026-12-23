"""Transfer, stereochemistry and net balance for the staged enone profile."""

from collections import Counter
from types import SimpleNamespace

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._cyanide_stages import (
    _KEYS,
    _endpoint,
    _predict,
    _register,
)

KEY = "KCN then H3O+ then BH3 then H3O+"


def _inventory(*parts):
    mol = Chem.AddHs(Chem.MolFromSmiles(".".join(parts)))
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for a in mol.GetAtoms()), Chem.GetFormalCharge(mol)


@pytest.mark.parametrize("source,target", [
    ("CC(=O)C=C", "CC(=O)CCCO"),
    ("CC(=O)[CH]=[CH2]", "CC(=O)CCCO"),
    ("O=C1C=CCCC1", "O=C1CC(CO)CCC1"),
    ("CC(=O)/C=C/C", "CC(=O)CC(C)CO"),
    ("C/C=C\\C(=O)C", "CC(=O)CC(C)CO"),
    ("CC(=O)C(C)=C(C)C", "CC(=O)C(C)C(C)(C)CO"),
    ("C=CC(=O)c1ccccc1", "OCCCC(=O)c1ccccc1"),
    ("C[C@H](O)CC(=O)C=C", "C[C@H](O)CC(=O)CCCO"),
    ("C[C@@H](O)CC(=O)C=C", "C[C@@H](O)CC(=O)CCCO"),
    ("C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC1=CC(=O)CC[C@@]13C",
     "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC1(CO)CC(=O)CC[C@@]13C"),
])
def test_transfer(source, target):
    result = kit.predict_reaction(source, "1) KCN 2) H3O+ 3) BH3 4) H3O+", enumerate_faces=True)
    assert result["candidates"].products.tolist() == [(Chem.CanonSmiles(target),)]
    assert not result["favored_groups"]
    audit, = result["audit"]["independent"]
    assert audit["mechanism"] == audit["net_balance"] == "pass"
    m = Chem.MolFromSmiles(source)
    for mol in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        notes = []
        result, = _predict(mol, KEY, "", None, notes)
        row = SimpleNamespace(**result)
        assert row.products == (Chem.CanonSmiles(target),)
        assert row.within == 0 and "1,2" in notes[0]
        assert row.changes["cyanide_stages"] == KEY
        assert _inventory(source, row.changes["net_inputs"]) == _inventory(
            *row.products, *row.changes["coproducts"])
        graph, name, note = _endpoint(mol, row, KEY)
        assert graph and name == row.mechanism, note
        assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(target)
        assert Chem.MolToSmiles(mol) == Chem.CanonSmiles(source)


def test_registered_example_and_negative_controls():
    profiles = []
    _register(lambda *args: profiles.append(args))
    registered = {profile[0].split("|")[0]: profile for profile in profiles}
    assert len(profiles) == len(registered)
    assert _KEYS == registered.keys() == {KEY, *(
        agent + ", Et3N then NaCN" + tail
        for agent in ("TsCl", "MsCl") for tail in ("", " then LiAlH4 then H3O+"))}
    profile = registered[KEY]
    m = Chem.MolFromSmiles(profile[4])
    result, = _predict(m, KEY, "thf", None, [])
    row = SimpleNamespace(**result)
    alpha, beta = row.sites[4][1], row.sites[5][1]
    cn = m.GetNumAtoms() + 1
    for field, value in [
        ("formed_bonds", [(alpha, cn), (cn, cn + 2)]),
        ("net_inputs", row.changes["net_inputs"].replace("[K+]", "[K]")),
        ("coproducts", row.changes["coproducts"][:-1]),
        ("bond_order_changes", [(alpha, beta, 1, 2)]),
    ]:
        bad = SimpleNamespace(**{**result, "changes": {**row.changes, field: value}})
        assert _endpoint(m, bad, KEY)[0] is None
    row.sites[5] = (0, alpha)
    assert _endpoint(m, row, KEY)[0] is None


@pytest.mark.parametrize("source", [
    "CC(=O)CC=C", "C=CC=O", "C=CC(=O)OC", "C=CC(=O)C=C",
    "C=CC(=O)CCC=C", "C=CC(=O)CC=O", "C=CC(=O)CC#N", "C=CC(=O)C.O",
    "C=CC(=O)[13CH3]", "C=CC(=O)C[O-]",
])
def test_scope(source):
    assert not _predict(Chem.MolFromSmiles(source), KEY, "", None, [])


def test_conditions():
    for label in ("KCN then BH3 then H3O+ then H3O+", "KCN then H3O+ then BH3"):
        with pytest.raises(ValueError, match="Unsupported reagent"):
            kit.predict_reaction("CC(=O)C=C", label)
    m = Chem.MolFromSmiles("CC(=O)C=C")
    assert not _predict(m, "KCN then H3O+", "", None, [])
    assert not _predict(m, KEY, "water", None, [])
    assert not _predict(m, KEY, "", 90, [])
