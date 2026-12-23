"""Initial ketal hydrolysis, atom origins and independent graph controls."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _ketal_cleavage as kc
from organic_chemistry_toolkit._independent_review import _electron_check, _inventory


@pytest.mark.parametrize("source,ketone,glycol", [
    ("C12(OCCO1)CC=CCC2", "O=C1CC=CCC1", "OCCO"),
    ("CC1(C)OCCO1", "CC(C)=O", "OCCO"),
    ("CC1([18O]CCO1)c1ccccc1", "CC(=O)c1ccccc1", "[18OH]CCO"),
    ("C[C@H](CC1(C)OCCO1)C/C=C/C", "C[C@H](CC(C)=O)C/C=C/C", "OCCO"),
    ("C[C@@H](CC1(C)OCCO1)C/C=C\\C", "C[C@@H](CC(C)=O)C/C=C\\C", "OCCO"),
])
def test_initial_cleavage(source, ketone, glycol):
    original = Chem.MolFromSmiles(source)
    for m in (original, Chem.RenumberAtoms(original, list(reversed(range(original.GetNumAtoms()))))):
        notes = []
        raw, = kc._predict(m, "water", None, notes)
        row = SimpleNamespace(**raw)
        assert row.products == (Chem.CanonSmiles(ketone), Chem.CanonSmiles(glycol))
        assert row.changes["coproducts"] == ("[OH3+]",)
        assert "brief, mild" in " ".join(notes)
        if "=" in source:
            assert "alkene migration" in " ".join(notes) and "Prolonged" in " ".join(notes)
        graph, _, _ = kc._endpoint(m, row)
        assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(ketone + "." + glycol)
        assert _inventory([m, Chem.MolFromSmiles(row.changes["net_inputs"])]) == _inventory(
            [graph, Chem.MolFromSmiles("[OH3+]")])
        steps = kc._path(m, row)
        assert [_electron_check(*step[1:]) for step in steps] == ["pass"] * 7
        c, left, _, _, right = kc._site(m)
        water = m.GetNumAtoms()
        assert steps[1][-1].GetAtomWithIdx(right).GetFormalCharge() == 1
        assert steps[1][-1].GetBondBetweenAtoms(c, left) is None
        assert steps[3][-1].GetBondBetweenAtoms(c, water).GetBondTypeAsDouble() == 1
        final = steps[-1][-1]
        assert final.GetBondBetweenAtoms(c, water).GetBondTypeAsDouble() == 2
        assert final.GetAtomWithIdx(water + 1).GetFormalCharge() == 1


@pytest.mark.parametrize("source", [
    "CC1OCCO1", "CC1(C)OCCCO1", "CC1(C)OC(C)CO1", "CC1(C)OCCO1.O",
    "CC1(C)OCCO1", "CC1(OCCO1)CC2(C)OCCO2",
])
def test_scope(source):
    medium = "methanol" if source == "CC1(C)OCCO1" else ""
    assert kc._predict(Chem.MolFromSmiles(source), medium, None, []) == []


@pytest.mark.parametrize("error", ["site", "charge", "migration", "missing glycol"])
def test_reject_wrong_endpoint(error):
    m = Chem.MolFromSmiles("C12(OCCO1)CC=CCC2")
    raw, = kc._predict(m, "", None, [])
    row = SimpleNamespace(**raw)
    if error == "site":
        row.sites[1] = row.sites[2]
    elif error == "charge":
        row.changes["coproducts"] = ("O",)
    elif error == "migration":
        row.products = (Chem.CanonSmiles("O=C1C=CCCC1"), "OCCO")
    else:
        row.products = row.products[:1]
    assert kc._endpoint(m, row)[0] is None
    with pytest.raises(ValueError, match="Inconsistent"):
        kc._path(m, row)
