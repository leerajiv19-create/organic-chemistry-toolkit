from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _epoxy_sequence as sequence
from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _electron_check
from organic_chemistry_toolkit.chmc42 import _ring_face

_PINENE = "CC1=CC[C@H]2C[C@@H]1C2(C)C"
_KEY_PRODUCT = "C[C@]1(O)[C@H](O)C[C@H]2C[C@@H]1C2(C)C"
_ORDER = (("mcpba",), ("naoh",))


@pytest.mark.parametrize("conditions", [
    "1. mCPBA 2. KOH", "mCPBA then hydroxide", "m-CPBA then NaOH, water",
    "i) m-chloroperoxybenzoic acid ii) sodium hydroxide",
])
def test_ordered_hydroxide_transfer(conditions):
    report = predict_reaction(_PINENE, conditions)
    assert report["favored_groups"] == [(Chem.CanonSmiles(_KEY_PRODUCT),)]
    assert len(report["minor_groups"]) == 1 and not report["excluded"]
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in report["audit"]["independent"])
    steps = generate_mechanism(_PINENE, conditions, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass"] * 8


def _mirror(s):
    m = Chem.MolFromSmiles(s)
    for atom in m.GetAtoms():
        atom.InvertChirality()
    return Chem.MolToSmiles(m)


def _rows(m):
    notes = []
    assert sequence._resolve(m, _ORDER) == sequence._KEY
    rows = [SimpleNamespace(**d) for d in sequence._predict(m, "", None, notes)]
    assert rows and "aqueous" in " ".join(notes)
    for row in rows:
        target, _, _ = sequence._endpoint(m, row)
        assert Chem.MolToSmiles(target) == row.products[0]
        steps = sequence._path(m, row)
        assert len(steps) == 4
        assert all(_electron_check(*step[1:]) == "pass" for step in steps)
        assert steps[0][-1].HasSubstructMatch(Chem.MolFromSmarts("[C]1[C]O1"))
        assert sorted(Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])).split(".")) == sorted(
            [*row.products, "O=C([O-])c1cccc(Cl)c1", "[OH-]"])
    return rows


@pytest.mark.parametrize("mirror", [False, True])
@pytest.mark.parametrize("extra", ["", "C"])
def test_bridge_faces_and_exact_retention_under_reordering(mirror, extra):
    s = extra + _PINENE
    key = extra + _KEY_PRODUCT
    other = key.replace("[C@]1(O)[C@H]", "[C@@]1(O)[C@@H]")
    if mirror:
        s, key, other = map(_mirror, (s, key, other))
    m = Chem.MolFromSmiles(s)
    order = list(range(m.GetNumAtoms()))
    for probe in (m, Chem.RenumberAtoms(m, order[::-1]), Chem.RenumberAtoms(m, order[3:] + order[:3]),
                  Chem.MolFromSmiles(Chem.MolToSmiles(m, rootedAtAtom=3, canonical=False))):
        rows = _rows(probe)
        assert {r.products[0]: r.within for r in rows} == {Chem.CanonSmiles(key): 1, Chem.CanonSmiles(other): 0}


def test_bridge_relative_faces_and_opening_site():
    m = Chem.MolFromSmiles(_PINENE)
    row = next(r for r in _rows(m) if r.within)
    attack, keep = row.changes["epoxy_sequence"][:2]
    assert (attack, keep) == (2, 1)
    ring = (1, 2, 3, 4, 5, 6)
    bridge = _ring_face(m, ring, 4, 7)
    epoxide, _, alkoxide, diol = [step[-1] for step in sequence._path(m, row)]
    for i in (attack, keep):
        assert _ring_face(epoxide, ring, i, 10) == -bridge
    for graph in (alkoxide, diol):
        assert _ring_face(graph, ring, keep, 10) == -bridge
        incoming = next(n.GetIdx() for n in graph.GetAtomWithIdx(attack).GetNeighbors() if n.GetAtomicNum() == 8)
        assert _ring_face(graph, ring, attack, incoming) == bridge


@pytest.mark.parametrize("s,expected", [
    ("C=C", ["OCCO"]),
    ("C/C=C/C", ["C[C@H](O)[C@@H](C)O"]),
    (r"C/C=C\C", ["C[C@@H](O)[C@@H](C)O", "C[C@H](O)[C@H](C)O"]),
    ("C1=CCCCC1", ["O[C@@H]1CCCC[C@H]1O", "O[C@H]1CCCC[C@@H]1O"]),
    ("C[C@H](CC)CC=C", ["C[C@H](CC)C[C@H](O)CO", "C[C@H](CC)C[C@@H](O)CO"]),
])
def test_anti_products(s, expected):
    rows = _rows(Chem.MolFromSmiles(s))
    assert {r.products[0] for r in rows} == set(map(Chem.CanonSmiles, expected))
    assert not any(r.within for r in rows)


def test_undefined_bridge_and_wrong_order():
    m = Chem.MolFromSmiles("CC1=CCC2CC1C2(C)C")
    assert [r.within for r in _rows(m)] == [0, 0]
    for stages in (_ORDER[::-1], (("mcpba", "naoh"),), (("mcpba",), ("naome",)), _ORDER[:1]):
        assert sequence._resolve(m, stages) is None
    assert not sequence._predict(m, "methanol", None, [])


@pytest.mark.parametrize("s", ["C=CC=C", "C=CCC=C", "CC=CC", "CC(C)=C(C)C", "C=C.O", "COC=C", "CC1CO1"])
def test_out_of_scope(s):
    m = Chem.MolFromSmiles(s)
    assert sequence._resolve(m, _ORDER) is None
    assert not sequence._predict(m, "", None, [])


def test_independent_check_rejects_syn_remote_inversion_and_bad_inventory():
    m = Chem.MolFromSmiles(_PINENE)
    row = next(r for r in _rows(m) if r.within)
    for wrong in (_KEY_PRODUCT.replace("[C@H](O)", "[C@@H](O)"), _mirror(_KEY_PRODUCT)):
        altered = SimpleNamespace(**{**vars(row), "products": (Chem.CanonSmiles(wrong),)})
        assert sequence._endpoint(m, altered)[0] is None
        with pytest.raises(ValueError):
            sequence._path(m, altered)
    for bad in ({"coproducts": ()}, {"net_inputs": "O"}, {"epoxy_sequence": (1, 2, 1, 1)}):
        altered = SimpleNamespace(**{**vars(row), "changes": {**row.changes, **bad}})
        assert sequence._endpoint(m, altered)[0] is None
