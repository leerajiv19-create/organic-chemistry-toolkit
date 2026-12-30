"""Independent checkpoints for the sodium/liquid ammonia worked example."""

from collections import Counter

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _lecture_sodium as sodium
from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._lecture_structures import _frames


_SNAPSHOTS = _frames["CHMB41"]["7"]["32–33"]


def test_mixed_width_reduction_tracks_each_donor_and_trans_product():
    report = sodium._report("Dissolving-metal reduction", _SNAPSHOTS)
    steps = report["steps"]
    assert steps.electrons_per_arrow.tolist() == [1, 2, 1, 2]
    assert steps.verified.all() and steps.independent_electrons.eq("pass").all()
    assert steps.charge.eq(0).all() and steps.electrons.eq(72).all()
    assert steps.mapped_before.tolist()[1:] == steps.mapped_after.tolist()[:-1]
    states = [_ledger_mol(s) for s in [steps.iloc[0].mapped_before, *steps.mapped_after]]
    identities = [(a.GetAtomicNum(), a.GetIsotope()) for a in states[0].GetAtoms()]
    for mol in states:
        assert [(a.GetAtomicNum(), a.GetIsotope()) for a in mol.GetAtoms()] == identities
    assert [{a.GetIdx() for a in m.GetAtoms() if a.GetNumRadicalElectrons()}
            for m in states] == [{4, 5}, {2, 5}, {2, 5}, set(), set()]
    assert [[m.GetAtomWithIdx(i).GetFormalCharge() for i in (1, 2)] for m in states] == [
        [0, 0], [-1, 0], [0, 0], [0, -1], [0, 0]]
    for h, expected in [(8, [6, 6, 1, 1, 1]), (9, [7, 7, 7, 7, 2])]:
        assert [m.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx() for m in states] == expected
    assert Counter(Chem.MolToSmiles(Chem.RemoveHs(states[-1])).split(".")) == Counter(
        {"C/C=C/C": 1, "[NH2-]": 2, "[Na+]": 2})
    assert report["candidates"].iloc[0].products == ("C/C=C/C",)


def test_wrong_electron_acceptor_fails_independent_check(monkeypatch):
    title, width, _ = sodium._MOVES[2]
    monkeypatch.setattr(sodium, "_MOVES", (*sodium._MOVES[:2], (title, width, [(5, 1, .32)]),
                                          sodium._MOVES[3]))
    with pytest.raises(ValueError, match="independent electron ledger fail"):
        sodium._report("wrong site", _SNAPSHOTS)


def test_z_target_and_isotopic_stock_substitution_are_rejected(monkeypatch):
    with pytest.raises(ValueError, match="State 4"):
        sodium._report("wrong geometry", _SNAPSHOTS.replace("C/C=C/C", "C/C=C\\C"))
    monkeypatch.setattr(sodium, "_STATES", tuple(s.replace("[H:9]", "[2H:9]") for s in sodium._STATES))
    with pytest.raises(ValueError, match="State 0"):
        sodium._report("wrong stock", _SNAPSHOTS)
