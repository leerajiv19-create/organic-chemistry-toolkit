"""Ordered acetylide alkylation and dry Grignard opening before aqueous workup."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _carbon_substitution as cs
from organic_chemistry_toolkit._independent_review import _electron_check, _inventory


def _outcomes(substrate, partner, key, medium=""):
    m, other = map(Chem.MolFromSmiles, (substrate, partner))
    outcomes = {}
    for data in cs._predict(m, other, key, medium, None, []):
        row = SimpleNamespace(**data)
        target, kind, _ = cs._endpoint(m, other, row, key)
        assert kind == row.mechanism
        assert (Chem.MolToSmiles(target),) == row.products
        product, = row.products
        assert product not in outcomes
        extras = row.changes["coproducts"]
        outcomes[product] = extras
        reagents = Chem.MolFromSmiles(row.changes["net_inputs"])
        assert _inventory([m, other, reagents]) == _inventory(
            [Chem.MolFromSmiles(s) for s in (product, *extras)])
        first, second = cs._path(m, other, row, key)
        for _, before, moves, after in (first, second):
            assert _electron_check(before, moves, after) == "pass"
        intermediate = first[-1]
        a, b, c, x = row.changes["carbon_substitution"]
        c += m.GetNumAtoms()
        x += m.GetNumAtoms()
        if key == cs._ALKYNE:
            assert intermediate.GetAtomWithIdx(a).GetFormalCharge() == -1
            assert intermediate.GetBondBetweenAtoms(c, x)
            assert not intermediate.GetBondBetweenAtoms(a, c)
        else:
            assert intermediate.GetAtomWithIdx(b).GetFormalCharge() == -1
            assert intermediate.GetBondBetweenAtoms(a, c)
            assert not intermediate.GetBondBetweenAtoms(a, b)
            assert not intermediate.GetBondBetweenAtoms(c, x)
            assert after.GetAtomWithIdx(b).GetTotalNumHs(includeNeighbors=True) == 1
        assert after.GetBondBetweenAtoms(a, c) and not after.GetBondBetweenAtoms(c, x)
    return outcomes


def test_alkyne_deprotonation_then_one_alkylation():
    assert _outcomes("C#C", "CI", cs._ALKYNE, "nh3") == {"C#CC": ("[Na+]", "N", "[I-]")}
    assert _outcomes("CC#C", "CCBr", cs._ALKYNE) == {"CC#CCC": ("[Na+]", "N", "[Br-]")}
    assert set(_outcomes("CC#C", "CC(C)CCl", cs._ALKYNE)) == {"CC#CCC(C)C"}
    assert set(_outcomes("CC#C", "C=CCBr", cs._ALKYNE)) == {"C=CCC#CC"}
    assert set(_outcomes("CC#C", "BrCC/C=C/C", cs._ALKYNE)) == {"CC#CCC/C=C/C"}


def test_labeled_alkyne_and_halide_inventory():
    assert _outcomes("[2H]C#CC", "C[81Br]", cs._ALKYNE) == {
        "CC#CC": ("[Na+]", "[2H]N", "[81Br-]")}
    assert set(_outcomes("[13CH]#C", "[13CH3]Cl", cs._ALKYNE)) == {
        "C#[13C][13CH3]", "[13CH]#C[13CH3]"}
    assert _outcomes("[2H]C#C", "CBr", cs._ALKYNE) == {
        "C#CC": ("[Na+]", "[2H]N", "[Br-]"), "[2H]C#CC": ("[Na+]", "N", "[Br-]")}


def test_backside_alkylation_of_isotopically_chiral_primary_halide():
    for before, after in [("@", "@@"), ("@@", "@")]:
        assert set(_outcomes("CC#C", f"[2H][C{before}H](C)Br", cs._ALKYNE)) == {
            f"[2H][C{after}H](C)C#CC"}
    assert set(_outcomes("C#C[C@H](C)CC", "CC[C@H](C)CBr", cs._ALKYNE)) == {
        "CC[C@H](C)CC#C[C@H](C)CC"}


def test_epoxide_terminal_attack_and_distinct_workup():
    assert _outcomes("C1CO1", "CC[Mg]Cl", cs._EPOXIDE, "drythf") == {
        "CCCCO": ("[Mg+][Cl]", "[OH-]")}
    assert set(_outcomes("CC1(C)CO1", "C[Mg]Br", cs._EPOXIDE)) == {"CCC(C)(C)O"}
    assert set(_outcomes("C1CO1", "c1ccccc1[Mg]Br", cs._EPOXIDE)) == {"OCCc1ccccc1"}
    assert set(_outcomes("C1CO1", "C=CC[Mg]Br", cs._EPOXIDE)) == {"C=CCCCO"}
    assert set(_outcomes("C1CO1", "CC[C@H](C)C[Mg]Cl", cs._EPOXIDE)) == {"CC[C@H](C)CCCO"}


def test_epoxide_mirrors_inversion_and_retention():
    for tag in ("@", "@@"):
        assert set(_outcomes(f"C[C{tag}H]1CO1", "C[Mg]Br", cs._EPOXIDE)) == {f"CC[C{tag}H](C)O"}
        # At CHD the replacement of O by methyl also swaps neighbor order.
        assert set(_outcomes(f"[2H][C{tag}H]1O[C{tag}H]1C", "C[Mg]Br", cs._EPOXIDE)) == {
            f"[2H][C{tag}H](C)[C{tag}H](C)O"}
    assert set(_outcomes("CC[C@H]1CO1", "C[Mg]Br", cs._EPOXIDE)) == {"CCC(O)CC"}


def test_isotopic_epoxide_termini_and_vinyl_geometry():
    extras = ("[25Mg+][81Br]", "[OH-]")
    assert _outcomes("[18O]1[13CH2]C1", "[13CH3][25Mg][81Br]", cs._EPOXIDE) == {
        "[13CH3][13CH2]C[18OH]": extras, "[13CH3]C[13CH2][18OH]": extras}
    for donor in ("C/C=C/[Mg]I", "I[Mg]/C=C/C"):
        assert set(_outcomes("C[C@@H]1CO1", donor, cs._EPOXIDE)) == {"C/C=C/C[C@@H](C)O"}
    assert set(_outcomes("C1CO1", r"Cl[Mg]/C=C\C", cs._EPOXIDE)) == {r"C/C=C\CCO"}


@pytest.mark.parametrize("partner", [
    "CF", "CC(Br)C", "CC(C)(C)I", "CC(C)(C)CBr", "Brc1ccccc1", "C=CBr", "CC=CCBr",
    "C#CCBr", "OCCBr", "BrCCBr", "CCBr.CI",
])
def test_incompatible_electrophiles(partner):
    assert not _outcomes("CC#C", partner, cs._ALKYNE)


@pytest.mark.parametrize("substrate,partner", [
    ("CC1OC1C", "C[Mg]Br"), ("OCC1CO1", "C[Mg]Cl"), ("C#CC1CO1", "C[Mg]Cl"),
    ("O=CCC1CO1", "C[Mg]Br"), ("C1OC1CC2CO2", "C[Mg]Br"), ("C1CO1", "C[Li]"),
    ("C1CO1", "OCC[Mg]Br"), ("C1CO1", "CC=CC[Mg]Br"), ("C1CO1", "C[C@H](CC)[Mg]Cl"),
])
def test_incompatible_openings(substrate, partner):
    assert not _outcomes(substrate, partner, cs._EPOXIDE)


def test_conditions_and_inconsistent_records():
    for substrate in ("CC#CC", "C#CCC#C", "C#CCO"):
        assert not _outcomes(substrate, "CBr", cs._ALKYNE)
    for s, t, key in [("CC#C", "CCBr", cs._ALKYNE), ("CC1CO1", "C[Mg]Cl", cs._EPOXIDE)]:
        assert not _outcomes(s, t, key, "water")
        m, partner = map(Chem.MolFromSmiles, (s, t))
        assert not cs._predict(m, None, key, "", None, [])
        row = SimpleNamespace(**cs._predict(m, partner, key, "", None, [])[0])
        for field, wrong in (("net_inputs", t), ("coproducts", ()), ("carbon_substitution", (0, 1, 2, 3))):
            bad = SimpleNamespace(**{**vars(row), "changes": {**row.changes, field: wrong}})
            assert cs._endpoint(m, partner, bad, key)[0] is None
            with pytest.raises(ValueError, match="endpoint"):
                cs._path(m, partner, bad, key)
