"""Blind positional-isomer controls and charge-resolved proton-transfer replay."""

from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import _diene_exchange as exchange
from organic_chemistry_toolkit._independent_review import _electron_check
from organic_chemistry_toolkit._reagent_interpreter import (
    _ion_pair,
    _ordered,
    _stages,
    _text,
)
from organic_chemistry_toolkit.electron_flow import _inventory

_ETHER = "COCC1C=CC=C1"
_LABEL = "1. Na⁺OMe⁻/MeOH 2. neutralize to pH 7"


def _rows(m):
    return [SimpleNamespace(**r) for r in exchange._predict(m, "meoh", None, [])]


def _resolve(m, label):
    return exchange._resolve(m, _stages(_ion_pair(_ordered(_text(label)))))


@pytest.mark.parametrize("label", [_LABEL, "sodium methoxide in methanol then neutralize",
                                  "1) MeOH, NaOMe 2) neutralization"])
def test_ordered_conditions(label):
    assert _resolve(Chem.MolFromSmiles(_ETHER), label) == exchange._KEY


@pytest.mark.parametrize("label", ["NaOMe/MeOH", "neutralize then NaOMe/MeOH",
                                  "NaOMe/MeOH then neutralize to pH 2",
                                  "NaOMe/MeOH then D2O", "NaOMe/EtOH then neutralize",
                                  "NaOMe/MeOH/MeI then neutralize"])
def test_incomplete_or_competing_conditions(label):
    assert _resolve(Chem.MolFromSmiles(_ETHER), label) is None


def test_ether_positions_and_recovery():
    m = Chem.MolFromSmiles(_ETHER)
    rows = _rows(m)
    assert len(rows) == 3
    assert {r.products for r in rows if not r.changes["recovered_constitution"]} == {
        ("COCC1=CC=CC1",), ("COCC1=CCC=C1",)}
    assert [r.products for r in rows if r.changes["recovered_constitution"]] == [(_ETHER,)]
    assert all(r.priority == r.within == 0 for r in rows)
    assert not exchange._predict(m, "dmso", 25, [])


@pytest.mark.parametrize("source,count", [(_ETHER, 3), ("C1=CCC=C1", 1),
                                          ("CC1=CC=CC1", 3), ("C[C@H]1C(CC)=CC=C1", 5)])
def test_all_paths(source, count):
    m = Chem.MolFromSmiles(source)
    rows = _rows(m)
    assert len({r.products for r in rows}) == len(rows) == count
    for row in rows:
        target, _, _ = exchange._endpoint(m, row)
        assert CalcMolFormula(target) == CalcMolFormula(m)
        steps = exchange._path(m, row)
        assert len(steps) == 3
        expected = _inventory(Chem.CombineMols(m, Chem.MolFromSmiles("C[O-].[OH3+]")))
        for _, before, arrows, after in steps:
            assert _inventory(before) == _inventory(after) == expected
            assert _electron_check(before, arrows, after) == "pass"
        intermediate = Chem.Mol(steps[0][-1])
        Chem.SanitizeMol(intermediate)
        assert sum(a.GetIsAromatic() for a in intermediate.GetAtoms()) == 5
        assert intermediate.GetAtomWithIdx(row.sites[1][1]).GetFormalCharge() == -1
        assert steps[1][-1].GetAtomWithIdx(m.GetNumAtoms() + 1).GetFormalCharge() == -1
        final = Chem.RemoveHs(steps[-1][-1])
        assert all(not a.GetFormalCharge() for a in final.GetAtoms())
        assert sorted(Chem.MolToSmiles(final).split(".")) == sorted([*row.products, "CO", "O"])


def test_remote_parity_and_ring_face_uncertainty():
    ensembles = []
    for tag in ("@", "@@"):
        m = Chem.MolFromSmiles(f"C[C{tag}H](OC)[C@H]1C(CC)=CC=C1")
        expected = {Chem.CanonSmiles(f"C[C{tag}H](OC)" + ring) for ring in (
            "C1C(CC)=CC=C1", "C1=C(CC)CC=C1", "C1=C(CC)C=CC1",
            "C1C(CC)C=CC=1", "C1C(CC)=CCC=1")}
        for graph in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
            rows = _rows(graph)
            assert {r.products[0] for r in rows} == expected
            for row in rows:
                assert exchange._path(graph, row)
        ensembles.append(expected)
    assert ensembles[0].isdisjoint(ensembles[1])


@pytest.mark.parametrize("source", [
    "CC1(C)C=CC=C1", "C1=CCCC1", "C1=CC=CCC1", "C1=CC2=CC=CC=C2C1",
    "CC1C=CC=C1.C", "OCC1C=CC=C1", "BrCC1C=CC=C1", "COC1C=CC=C1",
    "CC(=O)CC1C=CC=C1", "C=CC1C=CC=C1", "[CH2]C1C=CC=C1", "[CH-]1C=CC=C1",
    "[2H]C1C=CC=C1", "[13CH3]C1C=CC=C1", "[CH3:2]C1C=CC=C1",
])
def test_outside_scope(source):
    m = Chem.MolFromSmiles(source)
    assert m is not None and _resolve(m, _LABEL) is None and not _rows(m)


def test_reject_wrong_site_product_charge_or_workup():
    m = Chem.MolFromSmiles(_ETHER)
    first, second, _ = _rows(m)
    for replacement in ({"sites": second.sites}, {"products": second.products},
                        {"products": ("COC[c-]1cccc1",)},
                        *({"changes": {**first.changes, key: value}} for key, value in (
                            ("diene_exchange", (3, 4)), ("bond_order_changes", []),
                            ("net_inputs", "CO.[OH3+]"), ("coproducts", ("C[O-]", "O")),
                            ("recovered_constitution", True)))):
        row = SimpleNamespace(**{**vars(first), **replacement})
        assert exchange._endpoint(m, row)[0] is None
        with pytest.raises(ValueError):
            exchange._path(m, row)
