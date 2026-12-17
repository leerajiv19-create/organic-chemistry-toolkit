"""Direct checks of the aqueous Hg(II) pair ledger."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._mercury_flow import _mercury_path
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
