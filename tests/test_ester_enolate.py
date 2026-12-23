"""Standalone ester enolate profile and proton-transfer checks."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _ester_enolate as ester
from organic_chemistry_toolkit._independent_review import _electron_check


def test_registration_requires_amount():
    profiles = []
    ester._register(lambda *args: profiles.append(args))
    labels, _, _, _, example, template = profiles[0]
    assert labels.split("|")[0] == template == ester._KEY
    assert "LDA" not in labels.split("|")
    notes = []
    row, = ester._predict(Chem.MolFromSmiles(example), "", None, notes)
    assert "cold, dry" in " ".join(notes)
    assert "resonance" in row["selectivity"] and "No enolate E/Z" in row["stereo"]
    assert not row["geometry_options"]


@pytest.mark.parametrize("substrate, product", [
    ("CCOC(=O)CCc1ccccc1", "CCOC(=O)[CH-]Cc1ccccc1"),
    ("c1ccccc1CCC(=O)OCC", "CCOC(=O)[CH-]Cc1ccccc1"),
    ("CC(=O)OC", "[CH2-]C(=O)OC"),
    ("COC(=O)[C@H](C)CC", "COC(=O)[C-](C)CC"),
    ("COC(=O)C[C@@H](C)CC", "COC(=O)[CH-][C@@H](C)CC"),
])
def test_alpha_transfer(substrate, product):
    m = Chem.MolFromSmiles(substrate)
    raw, = ester._predict(m, "drythf", -78, [])
    row = SimpleNamespace(**raw)
    assert row.products == (Chem.MolToSmiles(Chem.MolFromSmiles(product)),)
    expected, _, _ = ester._endpoint(m, row)
    assert Chem.MolToSmiles(expected) == row.products[0]
    (_, before, moves, after), = ester._path(m, row)
    assert _electron_check(before, moves, after) == "pass"
    assert Chem.GetFormalCharge(before) == Chem.GetFormalCharge(after) == 0
    assert sorted(Chem.MolToSmiles(Chem.RemoveHs(after)).split(".")) == sorted(
        [*row.products, "[Li+]", "CC(C)NC(C)C"])
    (n, (_, h), _), ((alpha, h2), sink, _) = moves
    assert h == h2 and before.GetAtomWithIdx(h).GetAtomicNum() == 1
    assert alpha == sink == row.changes["proton_site"]
    assert before.GetBondBetweenAtoms(alpha, h) and not after.GetBondBetweenAtoms(alpha, h)
    assert after.GetAtomWithIdx(n).GetAtomicNum() == 7 and after.GetBondBetweenAtoms(n, h)


@pytest.mark.parametrize("substrate", [
    "CC(C)(C)C(=O)OC", "COC(=O)c1ccccc1", "CC(=O)O", "CC(=O)C", "CC(=O)Oc1ccccc1",
    "COC(=O)CC(=O)OC", "COC(=O)CCO", "COC(=O)CCN", "COC(=O)CC=C", "O=C1OCCC1",
    "COC(=O)CC.O", "COC(=O)[13CH3]", "COC(=O)[CH3:1]", "COC(=O)[CH2-]", "COC(=O)[CH2]",
])
def test_out_of_scope(substrate):
    assert not ester._predict(Chem.MolFromSmiles(substrate), "", None, [])


@pytest.mark.parametrize("medium, temp", [("water", -78), ("meoh", None), ("thf", 25)])
def test_conditions(medium, temp):
    assert not ester._predict(Chem.MolFromSmiles("CC(=O)OC"), medium, temp, [])


@pytest.mark.parametrize("error", ["site", "charge", "missing_li", "wrong_product"])
def test_reject_inconsistent_row(error):
    m = Chem.MolFromSmiles("CCOC(=O)CCc1ccccc1")
    raw, = ester._predict(m, "ether", 0, [])
    row = SimpleNamespace(**raw)
    if error == "site":
        row.changes["proton_site"] = 6
    elif error == "charge":
        row.changes["charge_change"] = 0
    elif error == "missing_li":
        row.changes["coproducts"] = ("CC(C)NC(C)C",)
    else:
        row.products = ("CCOC(=O)C[CH-]c1ccccc1",)
    assert ester._endpoint(m, row)[0] is None
    with pytest.raises(ValueError):
        ester._path(m, row)
