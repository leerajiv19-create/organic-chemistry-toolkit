"""Control edits retain stale predictor verdicts deliberately."""

import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


def test_activated_oxidation_checks_site_even_when_net_inventory_matches():
    start = "[18OH]CC=CC(O)C"
    report = predict_reaction(start, "MnO2", show=False)
    rows = report["candidates"]
    assert set(rows.products) == {(Chem.CanonSmiles(s),) for s in ("[18O]=CC=CC(O)C", "[18OH]CC=CC(=O)C")}
    assert all(e["mechanism"] == "pass" and e["electron_replay"] == "not checked"
               for e in report["audit"]["independent"])
    rows.at[0, "products"] = rows.at[1, "products"]
    wrong = _verify(report, [Chem.MolFromSmiles(start)])[0]
    assert wrong["atoms"] == "pass" and wrong["status"] == "fail"


@pytest.mark.parametrize("text", ["C=CC(O)OC", "C=CC(O)(O)C", "C=CC(O)(C)C", "OC(C)c1ccccc1"])
def test_activated_oxidation_outside_profile(text):
    assert predict_reaction(text, "MnO2", show=False)["candidates"].empty


def test_activated_oxidation_checks_isotope_placement_and_remote_stereo():
    start = "C/C=C/[C@H]([18OH])C[C@H](OC)C"
    report = predict_reaction(start, "MnO2", show=False)
    check, = report["audit"]["independent"]
    assert check["isotope_positions"] == check["stereo"] == "pass"
    for wrong in ("C/C=C/C(=O)C[C@H]([18O]C)C", "C/C=C/C(=[18O])C[C@@H](OC)C"):
        report["candidates"].at[0, "products"] = (Chem.CanonSmiles(wrong),)
        assert _verify(report, [Chem.MolFromSmiles(start)])[0]["status"] == "fail"


@pytest.mark.parametrize("key", ["Cl2", "Br2"])
def test_anti_halogenation_rejects_syn_and_remote_inversion(key):
    start = "C[C@@H](Br)C/C=C/C"
    report = predict_reaction(start, key, enumerate_faces=True)
    assert len(report["favored_groups"]) == 2
    assert all(item["stereo"] == "pass" for item in report["audit"]["independent"])
    element = key[:-1]
    for remote, right in (("@@", "@@"), ("@", "@")):
        wrong = Chem.CanonSmiles(f"C[C{remote}H](Br)C[C@@H]({element})[C{right}H](C){element}")
        assert (wrong,) not in report["favored_groups"]
        report["candidates"].at[0, "products"] = (wrong,)
        assert _verify(report, [Chem.MolFromSmiles(start)])[0]["status"] == "fail"
    assert not predict_reaction("CC=CCC", key)["favored_groups"]


def test_independent_arrow_inventory_detects_reversed_flow():
    from organic_chemistry_toolkit._independent_review import _electron_check
    before = Chem.MolFromSmiles("CBr.[Cl-]")
    after = Chem.MolFromSmiles("C(Cl).[Br-]")
    after = Chem.RenumberAtoms(after, [0, 2, 1])
    arrows = [(2, (2, 0), 0), ((0, 1), 1, 0)]
    assert _electron_check(before, arrows, after) == "pass"
    assert _electron_check(before, [(t, s, c) for s, t, c in arrows], after) == "fail"


def test_aromatic_replay_requires_correct_proton_and_pi_bond():
    from organic_chemistry_toolkit._independent_review import _electron_check
    from organic_chemistry_toolkit.electron_flow import _path

    m = Chem.MolFromSmiles("Cc1ccccc1")
    report = predict_reaction(m, "Br2/FeBr3")
    assert len(report["candidates"]) == 3
    for row in report["candidates"].itertuples():
        _, before, moves, after = _path(m, "Br2/FeBr3", row)[-1]
        assert _electron_check(before, moves, after) == "pass"
        assert _electron_check(before, moves[:-1], after) != "pass"
        assert _electron_check(before, [(t, s, c) for s, t, c in moves], after) != "pass"


def _case(smiles, key, second=None):
    report = predict_reaction(smiles, key, second=second)
    return report, [Chem.MolFromSmiles(s) for s in (smiles, second) if s]


def _tamper(report, **changes):
    frame = report["candidates"]
    for name, value in changes.items():
        frame.at[frame.index[0], name] = value


@pytest.mark.parametrize("key,wrong", [("Na/NH3", r"CC/C=C\C"), ("Lindlar", "CC/C=C/C")])
def test_partial_reduction_rejects_opposite_geometry(key, wrong):
    for start in ("CCC#CC", "CC#CCC", "C(#CCC)C"):
        report, inputs = _case(start, key)
        assert _verify(report, inputs)[0]["stereo"] == "pass"
        _tamper(report, products=(Chem.CanonSmiles(wrong),))
        rejection = _verify(report, inputs)[0]
        assert rejection["atoms"] == "pass"
        assert rejection["stereo"] == rejection["status"] == "fail"


def test_radical_hbr_rejects_alternative_at_wrong_site():
    report, inputs = _case("C=CCC1CCCCC1", "HBr/ROOR")
    assert all(a["mechanism"] == "pass" for a in _verify(report, inputs))
    _tamper(report, products=report["candidates"].iloc[1].products)
    assert _verify(report, inputs)[0]["mechanism"] == "fail"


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


@pytest.mark.parametrize("start,reagent,wrong", [
    ("C=CCC", "D2/Pd-C", "[2H]CCCC[2H]"),
    ("C[13CH2]SCC", "mCPBA", "[13CH3]CS(=O)CC"),
])
def test_label_inventory_alone_cannot_verify_positions(start, reagent, wrong):
    report, inputs = _case(start, reagent)
    assert _verify(report, inputs)[0]["isotopes"] == "pass"
    _tamper(report, products=(wrong,))
    check = _verify(report, inputs)[0]
    assert check["isotope_delta"] == check["expected_isotope_delta"]
    assert check["atoms"] == check["skeleton"] == "pass"
    assert check["isotopes"] == "pass"
    assert check["isotope_positions"] == check["status"] == "fail"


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
