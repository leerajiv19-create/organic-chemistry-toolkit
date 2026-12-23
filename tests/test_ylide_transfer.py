"""Direct graph, selectivity and electron tests for drawn Wittig partners."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _ylide_transfer as wt
from organic_chemistry_toolkit._independent_review import _electron_check, _inventory

_PH3 = "(c1ccccc1)(c1ccccc1)c1ccccc1"
_P = "[P+]" + _PH3
_ETHYLIDENE = "C[CH-]" + _P


@pytest.mark.parametrize("aldehyde,group,preferred", [
    ("C", "C", "Z"), ("CCC", "CC", "Z"), ("CC", "CC(=O)", "E"),
    ("CC", "O=C", "E"), ("CC[C@H](C)C", "CC(=O)", "E"),
    ("CC[C@@H](C)C", "CC(=O)", "E"), ("CCC(C)C", "C", "Z"),
    ("CC", "CC[C@H](C)C", "Z"), ("CC(C)", "C", None), ("CC", "CC(C)", None),
])
def test_alkene_set_and_oxide_provenance(aldehyde, group, preferred):
    a, b = map(Chem.MolFromSmiles, (aldehyde + "C=O", group + "[CH-]" + _P))
    tail = {"CC(=O)": "C(C)=O", "O=C": "C=O", "CC(C)": "C(C)C",
            "CC[C@H](C)C": "C[C@@H](C)CC"}.get(group, group)
    expected = {label: Chem.CanonSmiles(aldehyde + "/C=C" + direction + tail)
                for label, direction in (("E", "/"), ("Z", "\\"))}
    for reverse in (False, True):
        m, p = (Chem.RenumberAtoms(g, list(reversed(range(g.GetNumAtoms())))) if reverse else g
                for g in (a, b))
        notes = []
        rows = [SimpleNamespace(**r) for r in wt._predict(m, p, "thf", None, notes)]
        assert len(rows) == 2 and "salt-free" in " ".join(notes)
        assert {r.stereo[0]: r.products[0] for r in rows} == expected
        assert [r.stereo[0] for r in rows if r.within] == ([preferred] if preferred else [])
        for row in rows:
            graph = wt._endpoint(m, p, row)[0]
            assert Chem.MolToSmiles(graph) == row.products[0]
            assert row.changes["coproducts"] == ("O=P" + _PH3,)
            assert _inventory([m, p]) == _inventory([graph, Chem.MolFromSmiles("O=P" + _PH3)])
            steps = wt._path(m, p, row)
            assert [_electron_check(*step[1:]) for step in steps] == ["pass", "pass"]
            ring, end = (step[-1] for step in steps)
            assert steps[1][1] is ring
            c, o, ph, y = (i + slot * m.GetNumAtoms() for slot, i in
                           (row.sites[k] for k in range(1, 5)))
            assert any(set(indices) == {c, o, ph, y} for indices in ring.GetRingInfo().AtomRings())
            assert all(not atom.GetFormalCharge() for atom in ring.GetAtoms())
            tag = "@@" if row.stereo.startswith("E") else "@"
            relative = Chem.MolFromSmarts(f"[#6][C@H]1OP[C{tag}H]1[#6]")
            assert ring.HasSubstructMatch(relative, useChirality=True)
            assert end.GetBondBetweenAtoms(o, ph).GetBondType() == Chem.BondType.DOUBLE
            assert end.GetBondBetweenAtoms(c, y).GetStereo() == getattr(
                Chem.BondStereo, "STEREO" + row.stereo[0])


def test_abstention_and_corrupt_rows():
    m, p = map(Chem.MolFromSmiles, ("O=CCC", _ETHYLIDENE))
    rows = wt._predict(m, p, "", -78, [])
    assert len(rows) == 2 and not any(r["within"] for r in rows)
    for key, value in (("sites", {}), ("products", rows[1]["products"]),
                       ("changes", dict(rows[0]["changes"], coproducts=())),
                       ("changes", dict(rows[0]["changes"], formed_bonds=[]))):
        row = SimpleNamespace(**{**rows[0], key: value})
        assert wt._endpoint(m, p, row)[0] is None
        with pytest.raises(ValueError):
            wt._path(m, p, row)


@pytest.mark.parametrize("aldehyde,partner,medium", [
    ("CC=O", None, ""), ("CC=O", _ETHYLIDENE, "water"),
    ("CC(C)=O", _ETHYLIDENE, ""), ("O=C", _ETHYLIDENE, ""),
    ("O=CCC=O", _ETHYLIDENE, ""), ("O=Cc1ccccc1", _ETHYLIDENE, ""),
    ("C=CC=O", _ETHYLIDENE, ""), ("CC=O", "CC=P" + _PH3, ""),
    ("CC=O", "[CH2-]" + _P, ""), ("CC=O", "C[C-](C)" + _P, ""),
    ("CC=O", "c1ccccc1[CH-]" + _P, ""), ("CC=O", "C[CH-][P+](C)(C)C", ""),
    ("CC=O", "O=CCC[CH-]" + _P, ""), ("CC=O", _ETHYLIDENE + "C", ""),
    ("CC=O", _ETHYLIDENE + ".[Li+].[Br-]", ""), ("CC=[18O]", _ETHYLIDENE, ""),
])
def test_scope(aldehyde, partner, medium):
    p = Chem.MolFromSmiles(partner) if partner else None
    assert wt._predict(Chem.MolFromSmiles(aldehyde), p, medium, None, []) == []
