"""Independent stereochemical and inventory checks for thermal amine oxide elimination."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _cope_elimination as cope
from organic_chemistry_toolkit._independent_review import _electron_check


def _outcomes(smiles):
    m = Chem.MolFromSmiles(smiles)
    outcomes = set()
    for data in cope._predict(m, "", None, []):
        row = SimpleNamespace(**data)
        assert row.products not in outcomes
        outcomes.add(row.products)
        assert row.changes["net_inputs"] == "OO" and row.changes["coproducts"] == ("O",)
        graph, kind, _ = cope._endpoint(m, row)
        assert kind == row.mechanism
        assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(".".join(row.products))
        oxidation, elimination = cope._path(m, row)
        for _, start, moves, end in (oxidation, elimination):
            assert _electron_check(start, moves, end) == "pass"
        oxide = oxidation[-1]
        n, a, b = row.changes["cope_elimination"]
        assert oxide.GetAtomWithIdx(n).GetFormalCharge() == 1
        o, (_, h), _ = elimination[2][0]
        assert oxide.GetAtomWithIdx(o).GetFormalCharge() == -1
        assert oxide.GetBondBetweenAtoms(n, o) and oxide.GetBondBetweenAtoms(a, n)
        assert oxide.GetAtomWithIdx(h).GetAtomicNum() == 1 and oxide.GetBondBetweenAtoms(b, h)
        assert end.GetBondBetweenAtoms(o, h) and end.GetBondBetweenAtoms(n, o)
        assert not end.GetBondBetweenAtoms(a, n) and not end.GetBondBetweenAtoms(b, h)
        assert end.GetBondBetweenAtoms(a, b).GetBondType() == Chem.BondType.DOUBLE
        assert all(atom.GetFormalCharge() == 0 for atom in end.GetAtoms())
    return outcomes


def test_arms_and_coformed_hydroxylamines():
    assert _outcomes("CCN(CC)CC") == {("C=C", "CCN(O)CC")}
    assert _outcomes("CCN(C)CCC") == {("C=C", "CCCN(C)O"), ("C=CC", "CCN(C)O")}
    assert _outcomes("CN1C(C)CCCC1") == {("C=CCCCCN(C)O",)}
    rows = cope._predict(Chem.MolFromSmiles("CCN(C)CCC"), "water", 120, [])
    assert rows and not any(r["within"] or r["priority"] for r in rows)


def test_beta_substituent_cis_to_nitrogen_blocks_that_site_and_mirror():
    assert _outcomes("C[C@H]1CCCC[C@H]1N(C)C") == {("C[C@@H]1C=CCCC1", "CN(C)O")}
    assert _outcomes("C[C@@H]1CCCC[C@@H]1N(C)C") == {("C[C@H]1C=CCCC1", "CN(C)O")}
    assert _outcomes("C[C@H]1CCC[C@H]1N(C)C") == {("C[C@@H]1C=CCC1", "CN(C)O")}
    assert _outcomes("C[C@@H]1CCCC[C@H]1N(C)C") == {
        ("C[C@H]1C=CCCC1", "CN(C)O"), ("CC1=CCCCC1", "CN(C)O")}


def test_syn_geometry_inverts_on_one_center_but_not_both():
    s = "C[C@H](N(C)C)[C@H](C)CC"
    expected = {("C=C[C@H](C)CC", "CN(C)O"), ("C/C=C(\\C)CC", "CN(C)O")}
    assert _outcomes(s) == expected
    assert _outcomes("C[C@@H](N(C)C)[C@@H](C)CC") == {
        ("C=C[C@@H](C)CC", "CN(C)O"), ("C/C=C(\\C)CC", "CN(C)O")}
    assert _outcomes("C[C@H](N(C)C)[C@@H](C)CC") == {
        ("C=C[C@@H](C)CC", "CN(C)O"), ("C/C=C(/C)CC", "CN(C)O")}
    m = Chem.MolFromSmiles(s)
    reverse = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    assert _outcomes(Chem.MolToSmiles(reverse, canonical=False)) == expected
    assert {p for p, _ in _outcomes("CC(N(C)C)CC")} == {"C=CCC", "C/C=C/C", "C/C=C\\C"}


def test_remote_stereo_on_both_sides_of_cleavage():
    assert _outcomes("CCN(C)CC/C=C/C") == {
        ("C=C", "C/C=C/CCN(C)O"), ("C=C/C=C/C", "CCN(C)O")}
    assert _outcomes("CCN(C)CC[C@H](C)CC") == {
        ("C=C", "CC[C@@H](C)CCN(C)O"), ("C=C[C@H](C)CC", "CCN(C)O")}


@pytest.mark.parametrize("s", [
    "CCNC", "CC[NH+](C)C", "CC[N+](C)(C)C", "CC[N+](C)(C)[O-]", "CN(C)C", "CN(C)CC(C)(C)C",
    "CN1CCCCC1", "CN(C)[C@@H]1[C@H](C)CCC[C@H]1C", "CN(C)C1C(C)CCCC1C",
])
def test_missing_amine_or_missing_accessible_syn_h(s):
    assert not _outcomes(s)


def test_reject_wrong_inventory_geometry_and_site():
    m = Chem.MolFromSmiles("C[C@H](N(C)C)[C@H](C)CC")
    assert not cope._predict(m, "", 20, [])
    assert not cope._predict(m, "acid", 120, [])
    row = SimpleNamespace(**next(r for r in cope._predict(m, "", 120, [])
                                 if r["changes"]["reference_geometry"]))
    geometry = row.changes["reference_geometry"]
    for key, value in (("net_inputs", "O"), ("coproducts", ()), ("cope_elimination", (2, 1, 3)),
                       ("reference_geometry", "trans" if geometry == "cis" else "cis")):
        bad = SimpleNamespace(**{**vars(row), "changes": {**row.changes, key: value}})
        assert cope._endpoint(m, bad)[0] is None
        with pytest.raises(ValueError, match="Cope"):
            cope._path(m, bad)
