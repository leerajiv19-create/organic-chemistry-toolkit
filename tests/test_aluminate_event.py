from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import _aluminate_event as event


@pytest.mark.parametrize("source, expected", [
    ("[Li+].CCCC(N)O[AlH3-]", "CCCC=[NH2+].[O-][AlH3-].[Li+]"),
    ("[Li+].CCCC(OCC)O[AlH3-]", "CCCC=O.CCO[AlH3-].[Li+]"),
    ("[AlH3-]O[C@H](N)C(C)C.[Li+]", "CC(C)C=[NH2+].[O-][AlH3-].[Li+]"),
    ("[AlH3-]O[C@@H](OC)[C@H](C)CC.[Li+]", "O=C[C@H](C)CC.CO[AlH3-].[Li+]"),
])
def test_one_event(source, expected):
    m = Chem.MolFromSmiles(source)
    data, = event._predict(m, "", None, [])
    row = SimpleNamespace(**data)
    assert row.products[0] == Chem.CanonSmiles(expected.split(".")[0])
    assert Chem.CanonSmiles(".".join(row.products)) == Chem.CanonSmiles(expected)
    target, kind, _ = event._endpoint(m, row)
    assert kind == row.mechanism
    (_, before, moves, after), = event._path(m, row)
    assert len(moves) == 2
    assert Chem.MolToSmiles(before) == Chem.CanonSmiles(source)
    assert Chem.MolToSmiles(after) == Chem.MolToSmiles(target) == Chem.CanonSmiles(expected)
    assert CalcMolFormula(m) == CalcMolFormula(after)
    assert Chem.GetFormalCharge(after) == 0
    for i, atom in enumerate(after.GetAtoms()):
        original = m.GetAtomWithIdx(i)
        assert (atom.GetAtomicNum(), atom.GetTotalNumHs()) == (
            original.GetAtomicNum(), original.GetTotalNumHs())


@pytest.mark.parametrize("source", [
    "CC(N)O[AlH3-]", "[Na+].CC(N)O[AlH3-]", "[Li+].[Li+].CC(N)O[AlH3-]",
    "[Li+].CC(N)O[AlH3-].O", "[Li+].CC([NH3+])O[AlH3-]",
    "[Li+].CC(NC)O[AlH3-]", "[Li+].CC(O)O[AlH3-]", "[Li+].CCO[AlH3-]",
    "[Li+].CC(C)(OC)O[AlH3-]", "[Li+].CC(OC)O[BH3-]", "[Li+].CC1OCCC1O[AlH3-]",
    "[Li+].CC(N)O[AlH2-]C", "[Li+].CC(OC)O[AlH3-].[Cl-]",
])
def test_unsupported_site_or_salt(source):
    m = Chem.MolFromSmiles(source)
    assert event._site(m) is None
    assert not event._predict(m, "", None, [])


def test_reject_changed_site_salt_or_conditions():
    m = Chem.MolFromSmiles("[Li+].CC(OC)O[AlH3-]")
    assert not event._predict(m, "water", None, [])
    assert not event._predict(m, "", 0, [])
    data, = event._predict(m, "", None, [])
    for replacement in (
        dict(sites={**data["sites"], 1: (0, 0)}),
        dict(changes={"aluminate_event": (0, 1, 2, 3)}),
        dict(products=tuple(s.replace("Li", "Na") for s in data["products"])),
        dict(products=("CC=O", "C[O-]", "[AlH3]", "[Li+]")),
    ):
        row = SimpleNamespace(**(data | replacement))
        assert event._endpoint(m, row)[0] is None
        with pytest.raises(ValueError):
            event._path(m, row)
