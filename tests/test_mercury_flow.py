"""Direct checks of the aqueous Hg(II) pair ledger."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._mercury_flow import (
    _mercury_path, _sulfate_endpoint, _sulfate_path, _sulfate_rows,
)
from organic_chemistry_toolkit.electron_flow import _inventory, _transfer
from organic_chemistry_toolkit.prediction import predict_reaction


def _rows(s):
    return list(predict_reaction(s, "Hg(OAc)2/H2O")["candidates"].itertuples())


def _fragments(m):
    return sorted(Chem.MolToSmiles(Chem.RemoveHs(m)).split("."))


def test_practice_hexyne_enol_and_catalyst_balance():
    row, = _rows("CCC#CCC")
    m = Chem.MolFromSmiles("CCC#CCC")
    steps = _mercury_path(m, row)
    previous = steps[0][1]
    initial = _inventory(previous)
    extras = ["[OH3+]", "CC(=O)[O-]", Chem.CanonSmiles("[Hg+]OC(C)=O")]
    assert _fragments(previous) == sorted(["CCC#CCC", "O", *extras])
    for title, before, moves, after in steps:
        assert title and previous is before
        assert Chem.MolToSmiles(_transfer(before, moves)) == Chem.MolToSmiles(after)
        assert _inventory(Chem.MolFromSmiles(Chem.MolToSmiles(after))) == initial
        previous = after
    capture, vinyl, enol, oxonium, ketone = (step[-1] for step in steps)
    assert capture.HasSubstructMatch(Chem.MolFromSmarts("[OH2+]-C=C-[Hg]"))
    assert vinyl.HasSubstructMatch(Chem.MolFromSmarts("[OH]-C=C-[Hg]"))
    assert _fragments(enol) == sorted(["CCC=C(O)CC", *extras])
    assert _fragments(oxonium) == sorted(["CCCC(=[OH+])CC", "O", *extras[1:]])
    assert _fragments(ketone) == sorted(["CCCC(=O)CC", *extras])
    oxygen = next(a for a in steps[0][1].GetAtoms()
                  if a.GetAtomicNum() == 8 and a.GetDegree() == 2 and a.GetTotalNumHs(True) == 2)
    assert ketone.GetBondBetweenAtoms(row.sites[2][1], oxygen.GetIdx()).GetBondTypeAsDouble() == 2


@pytest.mark.parametrize("s,expected", [
    ("C#CCC", {"CCC(C)=O"}),
    ("CC#CCC", {"CCC(=O)CC", "CCCC(C)=O"}),
])
def test_terminal_and_internal_orientations(s, expected):
    products = set()
    for row in _rows(s):
        end = _mercury_path(Chem.MolFromSmiles(s), row)[-1][-1]
        assert row.products[0] in _fragments(end)
        products.update(row.products)
    assert products == expected


def test_reject_wrong_orientation_and_metadata():
    a, b = _rows("CC#CCC")
    for row in (a._replace(products=b.products), a._replace(sites={}),
                a._replace(template="terminal alkyne hydration"), a._replace(mechanism="hydration")):
        with pytest.raises(ValueError):
            _mercury_path(Chem.MolFromSmiles("CC#CCC"), row)


@pytest.mark.parametrize("s", [
    "CCC#CCC.O", "OCC#CCC", "C=CC#CCC", "CCC#CCC#C", "[13CH3]CC#CCC",
    "[CH2]CC#CCC", "[CH2+]CC#CCC", "CCC#CCC(C)C", "C1CC#CCCCC1",
])
def test_reject_out_of_scope(s):
    row, = _rows("CCC#CCC")
    with pytest.raises(ValueError, match="monoalkyne"):
        _mercury_path(Chem.MolFromSmiles(s), row)


@pytest.mark.parametrize("s,expected,reason", [
    ("C#CC(C)C", ["CC(=O)C(C)C"], "Markovnikov"),
    ("CC[C@H](C)CC#C", ["CC[C@H](C)CC(C)=O"], "Markovnikov"),
    ("C#CC1CCCC1", ["CC(=O)C1CCCC1"], "Markovnikov"),
    ("CC#CC", ["CCC(C)=O"], "Equivalent"),
    ("C1CCCCC1C#CC1CCCCC1", ["C1CCCCC1C(=O)CC1CCCCC1"], "Equivalent"),
    ("CC#CCC", ["CCCC(C)=O", "CCC(=O)CC"], "unranked"),
    ("CC#CC1CCCCCC1", ["CC(=O)CC1CCCCCC1", "CCC(=O)C1CCCCCC1"], "unranked"),
])
def test_sulfate_candidates_graph_and_replay(s, expected, reason):
    m = Chem.MolFromSmiles(s)
    notes = []
    rows = _sulfate_rows(m, "water", notes)
    assert len(rows) == len(expected)
    assert {r["products"][0] for r in rows} == set(map(Chem.CanonSmiles, expected))
    assert reason in " ".join(notes)
    extras = ["O", "[OH3+]", "[Hg+2]", "O=S(=O)([O-])[O-]", "O=S(=O)([O-])O"]
    for data in rows:
        row = SimpleNamespace(**data)
        assert row.priority == int(len(expected) == 1) and reason in row.selectivity
        assert row.changes["net_inputs"] == "O" and not row.changes["coproducts"]
        graph, kind, note = _sulfate_endpoint(m, row)
        assert kind == row.mechanism == "alkyne hydration" and note
        assert (Chem.MolToSmiles(graph),) == row.products
        steps = _sulfate_path(m, row)
        previous = steps[0][1]
        assert _fragments(previous) == sorted([Chem.CanonSmiles(s), "O", *extras])
        initial = _inventory(previous)
        assert initial[1] == 0
        for title, before, moves, after in steps:
            assert title and previous is before
            assert Chem.MolToSmiles(_transfer(before, moves)) == Chem.MolToSmiles(after)
            assert _inventory(Chem.MolFromSmiles(Chem.MolToSmiles(after))) == initial
            previous = after
        capture, vinyl, enol, oxonium, ketone = (step[-1] for step in steps)
        assert capture.HasSubstructMatch(Chem.MolFromSmarts("[OH2+]-C=C-[Hg+]"))
        assert vinyl.HasSubstructMatch(Chem.MolFromSmarts("[OH]-C=C-[Hg+]"))
        assert enol.HasSubstructMatch(Chem.MolFromSmarts("[OH]-C=C"))
        assert oxonium.HasSubstructMatch(Chem.MolFromSmarts("C=[OH+]"))
        assert _fragments(ketone) == sorted([*row.products, *extras])
        assert ketone.GetBondBetweenAtoms(row.sites[2][1], m.GetNumAtoms()).GetBondTypeAsDouble() == 2


@pytest.mark.parametrize("s", [
    "C#C", "CCC", "C#CC.O", "C#CCO", "C#CC=C", "C#Cc1ccccc1", "C#CC#C",
    "C#C[13CH3]", "[2H]C#CC", "C#C[CH3:1]", "C#C[CH2+]", "C#C[CH2]",
    "C1CC#CCCCC1", "C#CC1CCC1", "C#CC1CCCCCCC1", "C#CC1CCC2CCCCC2C1",
    "C#CC1CCC2(CC1)CCCCC2",
])
def test_sulfate_scope_rejects_invalid_substrates_even_with_sites(s):
    row, = _sulfate_rows(Chem.MolFromSmiles("C#CC"), "", [])
    m = Chem.MolFromSmiles(s)
    assert not _sulfate_rows(m, "", [])
    assert _sulfate_endpoint(m, SimpleNamespace(**row))[0] is None
    with pytest.raises(ValueError):
        _sulfate_path(m, SimpleNamespace(**row))


def test_sulfate_rejects_bad_conditions_and_sites_and_rebuilds_wrong_target():
    m = Chem.MolFromSmiles("CC#CCC")
    assert not _sulfate_rows(m, "drythf", [])
    a, b = _sulfate_rows(m, "aqueous", [])
    for change in ({"sites": {}}, {"mechanism": "hydration"}, {"template": "terminal alkyne hydration"}):
        row = SimpleNamespace(**(a | change))
        assert _sulfate_endpoint(m, row)[0] is None
        with pytest.raises(ValueError):
            _sulfate_path(m, row)
    swapped = SimpleNamespace(**(a | {"products": b["products"]}))
    assert Chem.MolToSmiles(_sulfate_endpoint(m, swapped)[0]) == a["products"][0]
    with pytest.raises(ValueError, match="ketone"):
        _sulfate_path(m, swapped)
