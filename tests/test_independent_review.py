"""Control edits retain stale predictor verdicts deliberately."""

import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


def test_independent_arrow_inventory_detects_reversed_flow():
    from organic_chemistry_toolkit._independent_review import _electron_check
    before = Chem.MolFromSmiles("CBr.[Cl-]")
    after = Chem.MolFromSmiles("C(Cl).[Br-]")
    after = Chem.RenumberAtoms(after, [0, 2, 1])
    arrows = [(2, (2, 0), 0), ((0, 1), 1, 0)]
    assert _electron_check(before, arrows, after) == "pass"
    assert _electron_check(before, [(t, s, c) for s, t, c in arrows], after) == "fail"


def _case(smiles, key, second=None):
    report = predict_reaction(smiles, key, second=second)
    return report, [Chem.MolFromSmiles(s) for s in (smiles, second) if s]


def _tamper(report, **changes):
    frame = report["candidates"]
    for name, value in changes.items():
        frame.at[frame.index[0], name] = value


def test_hydride_site_check_rejects_the_other_isomer_with_the_same_formula():
    report, inputs = _case("CC(=O)CCC=O", "NaBH4")
    assert all(r["mechanism"] == "pass" for r in _verify(report, inputs))
    _tamper(report, products=report["candidates"].iloc[1].products)
    check = _verify(report, inputs)[0]
    assert check["atoms"] == check["skeleton"] == "pass"
    assert check["mechanism"] == check["status"] == "fail"


def test_paths_and_spatial_inversion_are_independent_of_review_text():
    report, inputs = _case("C[C@H](Br)CC", "NaOH")
    report["candidates"]["verification"] = "bogus"
    report["audit"]["paths"] = []
    rows = _verify(report, inputs)
    assert json.loads(json.dumps(rows)) == rows
    assert [r["path"] for r in rows] == [1, 2, 3]
    assert all(r["status"] == "partial" and r["electron_replay"] == "not checked" for r in rows)
    assert rows[0]["stereo"] == "pass"
    assert rows[1]["stereo"] == "unknown" and rows[1]["unassigned"] == 1
    _tamper(report, products=("C[C@H](O)CC",))
    wrong = _verify(report, inputs)[0]
    assert wrong["atoms"] == wrong["skeleton"] == wrong["mechanism"] == "pass"
    assert wrong["stereo"] == wrong["status"] == "fail"


@pytest.mark.parametrize("product,field", [
    ("CC(C)CO", "skeleton"), ("CCCCO", "mechanism"), ("CC(O)CCC", "atoms"),
    ("CC([O-])CC", "charge"), ("[13CH3]C(O)CC", "isotopes"), ("CC(O)CC", "stereo"),
])
def test_tampered_products(product, field):
    report, inputs = _case("C[C@H](Br)CC", "NaOH")
    _tamper(report, products=(product,))
    row = _verify(report, inputs)[0]
    assert row["status"] == row[field] == "fail"


def test_mechanism_label_and_unassigned_start():
    report, inputs = _case("CC(Br)CC", "NaCN")
    assert _verify(report, inputs)[0]["stereo"] == "unknown"
    _tamper(report, mechanism="E2")
    assert _verify(report, inputs)[0]["mechanism"] == "fail"


def test_isotope_replacement_preserves_total_hydrogen():
    report, inputs = _case("CC=C", "D2/Pd-C")
    row = _verify(report, inputs)[0]
    assert row["isotope_delta"] == {"2H": 2} and row["isotopes"] == "pass"
    _tamper(report, products=("CCC",))
    wrong = _verify(report, inputs)[0]
    assert wrong["atoms"] == "pass" and wrong["isotopes"] == "fail"


def test_charged_endpoint_is_not_a_closed_equation():
    report, inputs = _case("Nc1ccccc1", "NaNO2/HCl")
    row = _verify(report, inputs)[0]
    assert row["charge"] == "pass" and row["charge_delta"] == 1
    assert row["mechanism"] == "unknown"
    _tamper(report, products=("c1ccccc1",))
    assert _verify(report, inputs)[0]["charge"] == "fail"


def test_partner_and_quench_screen():
    report, inputs = _case("CC=O", "Grignard", "CC[Mg]Br")
    row = _verify(report, inputs)[0]
    assert row["atom_delta"] == {"Mg": -1, "Br": -1, "H": 1}
    assert row["mechanism"] == row["skeleton"] == "pass"
    report["resolved_solvent"] = "water"
    assert _verify(report, inputs)[0]["compatibility"] == "caution"
    inputs[1] = Chem.MolFromSmiles("CC(C)[Mg]Br")  # same donor index, extra carbon
    assert _verify(report, inputs)[0]["atoms"] == "fail"


def test_unknown_grouped_products_empty_and_invalid():
    report, inputs = _case("CCC=CC", "O3/Me2S")
    row = _verify(report, inputs)[0]
    assert row["atom_delta"] == {"O": 2}
    assert row["status"] == row["skeleton"] == "unknown"
    _tamper(report, products=("",))
    assert _verify(report, inputs)[0]["status"] == "fail"
    assert _verify(*_case("CC", "NaBH4")) == []
