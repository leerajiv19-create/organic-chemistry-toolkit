from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _anion_closure as closure
from organic_chemistry_toolkit.chmc42 import _ring_face


_PROBE = r"C/C=C/C=C(C(F)(F)F)\[CH-]C"
_HEAT = (("heat",),)


def _rows(m):
    return [SimpleNamespace(**r) for r in closure._predict(m, "", None, [])]


def test_terminal_orientation_missing_both_relative_pairs_and_exact_replay():
    m = Chem.MolFromSmiles(_PROBE)
    assert closure._resolve(m, _HEAT) == closure._KEY
    assert closure._resolve(m, (("heat",), ("h2o",))) is None
    assert closure._resolve(m, (("hv",),)) is None
    rows = _rows(m)
    cis = {Chem.CanonSmiles(s) for s in ("FC(F)(F)[C-]1C=C[C@H](C)[C@@H]1C",
                                         "FC(F)(F)[C-]1C=C[C@@H](C)[C@H]1C")}
    trans = {Chem.CanonSmiles(s) for s in ("FC(F)(F)[C-]1C=C[C@H](C)[C@H]1C",
                                           "FC(F)(F)[C-]1C=C[C@@H](C)[C@@H]1C")}
    assert len(rows) == 4
    assert {r.products[0] for r in rows} == cis | trans
    for row in rows:
        assert "unspecified" in row.stereo
        assert closure._endpoint(m, row)[0] is not None
        (_, start, moves, end), = closure._path(m, row)
        assert Chem.MolToSmiles(start) == Chem.MolToSmiles(m)
        assert len(moves) == 3 and Chem.MolToSmiles(end) == row.products[0]
        ring = end.GetRingInfo().AtomRings()[0]
        assert (_ring_face(end, ring, 1, 0) == _ring_face(end, ring, 9, 10)) == (row.products[0] in cis)
    reverse = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    assert {r.products[0] for r in _rows(reverse)} == cis | trans


@pytest.mark.parametrize("smiles", [
    _PROBE.replace("\\", "/"), "C[CH-]/C=C/C=C", "C[CH-]CC=CC=C",
    "C[CH-]C=CC=C.[Na+]", "C[CH+]C=CC=C", "C[CH-]C=CC=CC=C",
])
def test_incompatible_or_out_of_scope(smiles):
    m = Chem.MolFromSmiles(smiles)
    assert closure._resolve(m, _HEAT) is None
    assert not _rows(m)


@pytest.mark.parametrize("smiles,count", [
    ("[CH2-]C=CC=C", 1), (r"C[CH-]/C=C\C=C", 2),
    ("C[CH-]C=CC=CC", 3), ("CC[CH-]C=CC=CC", 4),
])
def test_transfer_symmetry_and_conditions(smiles, count):
    m = Chem.MolFromSmiles(smiles)
    notes = []
    assert len(closure._predict(m, "thf", 80, notes)) == count
    if "/" not in smiles:
        assert any("assumes cis" in note for note in notes)
    assert not closure._predict(m, "water", 80, [])
    assert not closure._predict(m, "", 0, [])
    for row in _rows(m):
        assert closure._path(m, row)


def test_independent_review_rejects_remote_inversion_bad_charge_and_site():
    m = Chem.MolFromSmiles("C[C@H](F)C[CH-]C=CC=C")
    mirror = Chem.MolFromSmiles("C[C@@H](F)C[CH-]C=CC=C")
    row = _rows(m)[0]
    assert closure._path(m, row)
    assert closure._endpoint(mirror, row)[0] is None
    wrong = SimpleNamespace(**vars(row))
    wrong.products = (row.products[0].replace("[CH-]", "[CH+]"),)
    assert closure._endpoint(m, wrong)[0] is None
    row.changes["anion_closure"] = row.changes["anion_closure"][::-1]
    with pytest.raises(ValueError, match="Inconsistent"):
        closure._path(m, row)
