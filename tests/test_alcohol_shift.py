"""Secondary alcohol chlorination: competing cations, atom provenance and stereochemistry."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _alcohol_shift as shift
from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _electron_check
from organic_chemistry_toolkit._product_review import _review

_CALGARY = "CCC[C@H](C)[C@@H](O)CC"


def test_profile_keeps_direct_and_shifted_replays_separate():
    result = predict_reaction(_CALGARY, "HCl")
    assert not result["favored_groups"]
    assert ("CCCC(C)(Cl)CCC",) in result["candidates"].products.tolist()
    assert all(r["net_balance"] == r["mechanism"] == "pass" for r in result["audit"]["independent"])
    steps = generate_mechanism(_CALGARY, "HCl", show=False)["steps"]
    assert steps.path.nunique() == len(result["candidates"]) == 10
    assert steps.independent_electrons.tolist() == ["pass"] * 34


def _check(start):
    m = Chem.MolFromSmiles(start)
    rows = shift._predict(m, "HCl", "", None, [])
    accepted, excluded = _review(m, rows, None, "HCl")
    assert accepted and not excluded
    products = {}
    for data in accepted:
        row = SimpleNamespace(**data)
        expected, mechanism, _ = shift._endpoint(row, m, "HCl")
        assert mechanism == row.mechanism
        assert row.products == (Chem.MolToSmiles(expected),)
        products.setdefault(mechanism, set()).add(row.products[0])
        steps = shift._path(m, "HCl", row)
        assert all(_electron_check(before, moves, after) == "pass" for _, before, moves, after in steps)
        assert sorted(Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])).split(".")) == sorted(
            [*row.products, *row.changes["coproducts"]])
        assert sum(a.GetFormalCharge() for a in steps[-1][-1].GetAtoms()) == 0
        assert len(steps) == (4 if row.changes["alcohol_shift"] else 3)
    assert sum(map(len, products.values())) == len(rows)
    return products


def test_rearranged_chloride_and_unshifted_diastereomers():
    products = _check(_CALGARY)
    assert products["SN1 with hydride shift"] == {"CCCC(C)(Cl)CCC"}
    assert products["SN1"] == {Chem.CanonSmiles(f"CCC[C@H](C)[C{tag}H](Cl)CC") for tag in ("@", "@@")}
    # Both cations can give 4-methylhept-3-ene; the other beta sites differ.
    shared = products["E1"] & products["E1 with hydride shift"]
    assert len(shared) == 2
    assert {Chem.CanonSmiles(s, useChiral=False) for s in shared} == {"CCC=C(C)CCC"}
    assert products["E1 with hydride shift"] - shared == {"C=C(CCC)CCC"}
    assert products["E1"] - shared == {
        Chem.CanonSmiles(f"C/C=C{direction}[C@@H](C)CCC") for direction in ("/", "\\")}


def test_hydrogen_moves_with_bonding_pair_before_chloride_capture():
    m = Chem.MolFromSmiles(_CALGARY)
    data = next(r for r in shift._predict(m, "HCl", "", None, [])
                if r["mechanism"] == "SN1 with hydride shift")
    protonated, secondary, tertiary, final = [step[-1] for step in shift._path(m, "HCl", SimpleNamespace(**data))]
    c, o, donor = (data["sites"][i][1] for i in (1, 2, 3))
    cl = m.GetNumAtoms()
    assert protonated.GetAtomWithIdx(o).GetFormalCharge() == 1
    assert protonated.GetAtomWithIdx(cl).GetFormalCharge() == -1
    assert secondary.GetBondBetweenAtoms(c, o) is None
    assert secondary.GetAtomWithIdx(c).GetFormalCharge() == 1
    assert secondary.GetAtomWithIdx(c).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
    h, = [a.GetIdx() for a in secondary.GetAtomWithIdx(donor).GetNeighbors() if a.GetAtomicNum() == 1]
    assert tertiary.GetBondBetweenAtoms(donor, h) is None and tertiary.GetBondBetweenAtoms(c, h)
    assert tertiary.GetAtomWithIdx(c).GetFormalCharge() == 0
    assert tertiary.GetAtomWithIdx(donor).GetFormalCharge() == 1
    assert tertiary.GetAtomWithIdx(donor).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
    assert final.GetBondBetweenAtoms(donor, cl) and final.GetBondBetweenAtoms(c, h)
    assert final.GetAtomWithIdx(o).GetTotalNumHs(includeNeighbors=True) == 2


def test_unequal_arms_permit_both_shifted_faces_across_atom_orders():
    start = "CC[C@H](O)[C@@H](CC)C"
    products = _check(start)
    assert products["SN1 with hydride shift"] == {
        Chem.CanonSmiles(f"CCC[C{tag}](C)(Cl)CC") for tag in ("@", "@@")}
    for alt in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 4, randomSeed=2023):
        assert _check(alt) == products


def test_equivalent_methyl_arms_do_not_acquire_false_geometry():
    products = _check("CC(O)C(C)C")
    assert products["E1 with hydride shift"] == {"CC=C(C)C", "C=C(C)CC"}
    assert products["SN1 with hydride shift"] == {"CCC(C)(C)Cl"}
    assert len(products["SN1"]) == 2


def test_independent_endpoint_rejects_misplaced_chloride_and_invalid_inventory():
    m = Chem.MolFromSmiles(_CALGARY)
    row = SimpleNamespace(**next(r for r in shift._predict(m, "HCl", "", None, [])
                                 if r["mechanism"] == "SN1 with hydride shift"))
    row.products = ("CCC[C@H](C)[C@H](Cl)CC",)
    assert Chem.MolToSmiles(shift._endpoint(row, m, "HCl")[0]) == "CCCC(C)(Cl)CCC"
    with pytest.raises(ValueError, match="endpoint"):
        shift._path(m, "HCl", row)
    row.changes["coproducts"] = []
    assert shift._endpoint(row, m, "HCl")[0] is None


@pytest.mark.parametrize("start", [
    "CC(C)CO", "CC(C)(O)C(C)C", "CCC(O)CC", "CC(C)C(O)C(C)C", "CC(O)C(C)(C)C",
    "CC(O)C1CCCC1", "CC(O)C(C)C=C", "CC(O)C(C)CO", "CC(O)C(C)C.Cl", "CC(O)C(C)[13CH3]",
    "CC([O-])C(C)C", "CC(O)C(C)c1ccccc1",
])
def test_reject_other_alcohol_classes_and_ambiguous_or_activated_donors(start):
    assert shift._predict(Chem.MolFromSmiles(start), "HCl", "", None, []) is None


def test_hbr_keeps_the_actual_halide_in_capture_and_elimination():
    m = Chem.MolFromSmiles(_CALGARY)
    result = predict_reaction(_CALGARY, "HBr")
    assert ("CCCC(C)(Br)CCC",) in result["candidates"].products.tolist()
    assert not result["favored_groups"]
    for row in result["candidates"].itertuples():
        assert shift._endpoint(row, m, "HCl")[0] is None
        assert shift._endpoint(row, m, "HBr")[0] is not None
        expected = ["O"] if row.mechanism.startswith("SN1") else ["[OH3+]", "[Br-]"]
        assert row.changes["coproducts"] == expected
        assert all(_electron_check(before, moves, after) == "pass"
                   for _, before, moves, after in shift._path(m, "HBr", row))


@pytest.mark.parametrize("key", ["HCl", "HBr"])
def test_hydrogen_halides_without_competing_alcohol_solvent(key):
    m = Chem.MolFromSmiles(_CALGARY)
    assert shift._predict(m, "HI", "", None, []) is None
    assert shift._predict(m, key, "meoh", None, []) is None
    notes = []
    assert shift._predict(m, key, "water", 70, notes)
    assert any("Water" in n for n in notes) and any("Heating" in n for n in notes)
