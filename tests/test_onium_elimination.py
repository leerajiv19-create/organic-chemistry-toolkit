"""Hofmann elimination: complete product inventories and one concerted step."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _onium_elimination as onium


def _outcomes(smiles):
    m = Chem.MolFromSmiles(smiles)
    result = {}
    for data in onium._predict(m, "", None, []):
        row = SimpleNamespace(**data)
        expected, kind, _ = onium._endpoint(m, row)
        assert kind == row.mechanism
        assert Chem.MolToSmiles(expected) == Chem.CanonSmiles(".".join(row.products))
        (_, start, moves, end), = onium._path(m, row)
        assert len(moves) == 3
        o, (_, h), _ = moves[0]
        assert start.GetAtomWithIdx(o).GetFormalCharge() == -1
        assert start.GetAtomWithIdx(h).GetAtomicNum() == 1
        assert end.GetBondBetweenAtoms(o, h)
        assert all(atom.GetFormalCharge() == 0 for atom in end.GetAtoms())
        key = (*row.products, *row.changes["coproducts"])
        assert key not in result
        result[key] = row.within
    return result


def test_distinct_arms_keep_their_own_tertiary_amine():
    assert _outcomes("CC(C)C[N+](C)(C)CCC") == {
        ("C=CC", "CC(C)CN(C)C", "O"): 1,
        ("C=C(C)C", "CCCN(C)C", "O"): 0,
    }
    assert _outcomes("CC[N+](CC)(CC)CC") == {("C=C", "CCN(CC)CC", "O"): 0}


def test_tethered_amine_and_exocyclic_competition():
    assert _outcomes("C[N+]1(C)CC(C)CCC1") == {
        ("C=CCC(C)CN(C)C", "O"): 1,
        ("C=C(C)CCCN(C)C", "O"): 0,
    }
    assert _outcomes("C[N+]1(C)CCCC1") == {("C=CCCN(C)C", "O"): 0}
    assert _outcomes("C[N+](C)(C)C1(C)CCCCC1") == {
        ("C=C1CCCCC1", "CN(C)C", "O"): 1,
        ("CC1=CCCCC1", "CN(C)C", "O"): 0,
    }


def test_trans_diaxial_constraint_and_retained_remote_center():
    trans = _outcomes("C[C@@H]1CCCC[C@H]1[N+](C)(C)C")
    cis = _outcomes("C[C@H]1CCCC[C@H]1[N+](C)(C)C")
    assert {p for p, *_ in trans} == {"C[C@H]1C=CCCC1"}
    assert {p for p, *_ in cis} == {"C[C@@H]1C=CCCC1", "CC1=CCCCC1"}


def test_anti_geometry_and_atom_order():
    substrate = "C[C@H]([N+](C)(C)C)[C@H](C)CC"
    rows = _outcomes(substrate)
    assert {p for p, *_ in rows} == {"C=C[C@H](C)CC", "C/C=C(/C)CC"}
    m = Chem.MolFromSmiles(substrate)
    reverse = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    assert _outcomes(Chem.MolToSmiles(reverse, canonical=False)) == rows
    assert {p for p, *_ in _outcomes("C[C@H]([N+](C)(C)C)[C@@H](C)CC")} == {
        "C=C[C@@H](C)CC", "C/C=C(\\C)CC"}
    assert {p for p, *_ in _outcomes("CC([N+](C)(C)C)CC")} == {"C=CCC", "C/C=C/C", "C/C=C\\C"}


def test_remote_stereo_follows_carbon_chain_even_into_coproduct():
    assert _outcomes("CC[N+](C)(C)CC/C=C/C") == {
        ("C=C", "C/C=C/CCN(C)C", "O"): 0,
        ("C=C/C=C/C", "CCN(C)C", "O"): 0,
    }
    assert _outcomes("CC[N+](C)(C)CC[C@H](C)CC") == {
        ("C=C", "CC[C@@H](C)CCN(C)C", "O"): 1,
        ("C=C[C@H](C)CC", "CCN(C)C", "O"): 0,
    }


@pytest.mark.parametrize("s", ["CCC[N+](C)(C)CCCC", "C[N+](C)(C)C(C)Cc1ccccc1"])
def test_tie_or_conjugation_withholds_preference(s):
    rows = _outcomes(s)
    assert len(rows) > 1 and not any(rows.values())


def test_charge_and_inventory_controls():
    for s in ("CCN(C)C", "CC[NH+](C)C", "C[N+](C)(C)CC(C)(C)C", "C[N+](C)(C)CC.[Cl-]"):
        assert not _outcomes(s)
    m = Chem.MolFromSmiles("CC[N+](C)(C)C")
    assert not onium._predict(m, "", 20, [])
    row = SimpleNamespace(**onium._predict(m, "water", 100, [])[0])
    row.changes["coproducts"] = ("C[NH+](C)C", "O")
    assert onium._endpoint(m, row)[0] is None
    with pytest.raises(ValueError, match="Hofmann"):
        onium._path(m, row)
