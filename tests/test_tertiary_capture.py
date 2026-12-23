"""Direct tertiary solvolysis: both faces, competing beta losses and complete ledgers."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _tertiary_capture as capture
from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _electron_check
from organic_chemistry_toolkit._product_review import _review


@pytest.mark.parametrize("start,paths,steps", [("CC[C@](I)(C)CCC", 7, 16), ("C[C@]1(Cl)[C@H](C)CCC1", 5, 12)])
def test_profile_replays_both_faces_and_elimination(start, paths, steps):
    result = predict_reaction(start, "MeOH")
    assert result["favored"] is None and not result["minor_groups"]
    ethers = result["candidates"].query("mechanism == 'SN1'")
    assert len(ethers) == 2 and set(result["favored_groups"]) == set(ethers.products)
    assert len({Chem.CanonSmiles(p, useChiral=False) for p, in ethers.products}) == 1
    for reagent, temp in (("MeOH", 65), ("EtOH", 20)):
        assert not predict_reaction(start, reagent, temperature=temp)["favored_groups"]
    assert len(result["candidates"]) == paths
    assert all(p["net_balance"] == p["mechanism"] == "pass" for p in result["audit"]["independent"])
    replay = generate_mechanism(start, "MeOH", show=False)["steps"]
    assert len(replay) == steps and set(replay.independent_electrons) == {"pass"}


def _check(smiles, key="MeOH", medium=""):
    m = Chem.MolFromSmiles(smiles)
    rows = capture._predict(m, key, medium, None, [])
    accepted, excluded = _review(m, rows, None, key, medium)
    assert not excluded and accepted
    products = {"SN1": set(), "E1": set()}
    for data in accepted:
        row = SimpleNamespace(**data)
        expected, mechanism, _ = capture._endpoint(row, m, key)
        assert mechanism == row.mechanism and Chem.MolToSmiles(expected) == row.products[0]
        products[mechanism].add(row.products[0])
        steps = capture._path(m, key, row)
        assert len(steps) == (3 if mechanism == "SN1" else 2)
        c, x = (row.sites[i][1] for i in (1, 2))
        ion = steps[0][-1]
        assert ion.GetAtomWithIdx(c).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        assert ion.GetAtomWithIdx(c).GetFormalCharge() == 1
        assert ion.GetAtomWithIdx(x).GetFormalCharge() == -1
        for _, before, moves, after in steps:
            assert _electron_check(before, moves, after) == "pass"
        assert sorted(Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])).split(".")) == sorted(
            [*row.products, *row.changes["coproducts"]])
    assert sum(map(len, products.values())) == len(rows)
    assert len({(r["priority"], r["within"]) for r in rows if r["mechanism"] == "SN1"}) == 1
    return products


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_acyclic_capture_converges_on_both_enantiomers(tag):
    products = _check(f"CC[C{tag}](I)(C)CCC")
    assert products["SN1"] == {Chem.CanonSmiles(f"CC[C{face}](C)(OC)CCC") for face in ("@", "@@")}
    assert len(products["E1"]) == 5  # terminal plus two internal E/Z pairs
    assert {Chem.CanonSmiles(s, useChiral=False) for s in products["E1"]} == {
        "C=C(CC)CCC", "CC=C(C)CCC", "CCC=C(C)CC"}


@pytest.mark.parametrize("neighbor", ["@", "@@"])
def test_cyclopentyl_capture_retains_neighbor_not_a_racemate(neighbor):
    products = _check(f"C[C{neighbor}]1(Cl)[C{neighbor}H](C)CCC1", medium="methanol")
    assert products["SN1"] == {
        Chem.CanonSmiles(f"C[C{face}]1(OC)[C{neighbor}H](C)CCC1") for face in ("@", "@@")}
    assert products["E1"] == {Chem.CanonSmiles(s) for s in (
        "CC1=C(C)CCC1", f"C=C1[C{neighbor}H](C)CCC1", f"CC1[C{neighbor}H](C)CCC=1")}


def test_ethanol_bromide_exocyclic_geometry_and_atom_order():
    source = Chem.MolFromSmiles("CC[C@]1(Br)[C@@H](CCC)CCC1")
    variants = Chem.MolToRandomSmilesVect(source, 5, randomSeed=77)
    products = _check(variants[0], "EtOH", "ethanol")
    assert products["SN1"] == {
        Chem.CanonSmiles(f"CC[C{face}]1(OCC)[C@@H](CCC)CCC1") for face in ("@", "@@")}
    assert len(products["E1"]) == 4
    for smiles in variants[1:]:
        assert _check(smiles, "EtOH") == products


def test_reject_changed_face_neighbor_and_inventory():
    m = Chem.MolFromSmiles("C[C@]1(Cl)[C@H](C)CCC1")
    row = SimpleNamespace(**capture._predict(m, "MeOH", "", None, [])[0])
    expected, _, _ = capture._endpoint(row, m, "MeOH")
    for wrong in ("C[C@@]1(OC)[C@H](C)CCC1", "C[C@]1(OC)[C@@H](C)CCC1"):
        row.products = (Chem.CanonSmiles(wrong),)
        assert Chem.MolToSmiles(capture._endpoint(row, m, "MeOH")[0]) == Chem.MolToSmiles(expected)
        with pytest.raises(ValueError, match="endpoint"):
            capture._path(m, "MeOH", row)
    row.changes["coproducts"] = ["[Cl-]"]
    assert capture._endpoint(row, m, "MeOH")[0] is None


@pytest.mark.parametrize("start", [
    "Cl", "CC(C)(Cl)C", "CCC(Br)(C)CCC", "C[C@H](Cl)CC", "CC[C@](F)(C)CCC",
    "C[C@]1(Cl)C(C)CCC1", "C[C@]1(Cl)[C@H](C)CCCC1", "CC[C@](Br)(C)C(C)C",
    "CC[C@](I)(C)CC=C", "CC[C@](I)(C)CCO", "CC[C@](I)(C)CCC.[Na+]", "CC[C@](I)(C)CC[13CH3]",
])
def test_outside_scope_falls_through(start):
    assert capture._predict(Chem.MolFromSmiles(start), "MeOH", "", None, []) is None


def test_other_reagent_or_competing_solvent_falls_through():
    m = Chem.MolFromSmiles("CC[C@](I)(C)CCC")
    for key, medium in (("MeOH", "ethanol"), ("EtOH", "water"), ("NaOMe", "meoh")):
        assert capture._predict(m, key, medium, None, []) is None


@pytest.mark.parametrize("start,conditions,preferred,steps", [
    ("CC(C)(Br)c1ccccc1", "water", "CC(C)(O)c1ccccc1", 5),
    ("CCC(I)(c1ccccc1)c1ccccc1", "H2O", "CCC(O)(c1ccccc1)c1ccccc1", 5),
    ("CC(Br)(c1ccccc1)c1ccccc1", "heat, DMSO", "C=C(c1ccccc1)c1ccccc1", 2),
    ("CCCCC(I)(c1ccccc1)c1ccccc1", "DMSO, heat", "CCCC=C(c1ccccc1)c1ccccc1", 2),
])
def test_equivalent_arms_and_benzylic_solvent(start, conditions, preferred, steps):
    for s in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 5, randomSeed=100):
        result = predict_reaction(s, conditions)
        assert result["favored_groups"] == [(Chem.CanonSmiles(preferred),)]
        assert not result["excluded"]
        assert all(a["net_balance"] == a["mechanism"] == "pass" for a in result["audit"]["independent"])
        flow = generate_mechanism(s, conditions, show=False)["steps"]
        assert flow.independent_electrons.tolist() == ["pass"] * steps
        if conditions in {"H2O", "water"}:
            assert set(result["candidates"].mechanism) == {"SN1", "E1"}
            assert not predict_reaction(s, conditions, temperature=75)["favored_groups"]


@pytest.mark.parametrize("start", [
    "CC(C)(Br)c1ccccc1", "CC(Br)c1ccccc1", "CCC(Br)(c1ccccc1)c1ccc(C)cc1",
    "CC(C)C(Br)(c1ccccc1)c1ccccc1", "CC(Cl)(c1ccccc1)c1ccccc1", "CC(Br)(c1ccccc1)c1ccccc1.O",
])
def test_hot_dmso_not_universal_elimination(start):
    assert predict_reaction(start, capture._HOT)["candidates"].empty


def test_remote_geminal_substitution_leaves_only_one_stereocenter():
    for tag in ("@", "@@"):
        start = f"CC[C{tag}]1(Br)CC(C)(C)CC1"
        result = predict_reaction(start, "CH3OH")
        assert set(result["favored_groups"]) == {
            (Chem.CanonSmiles(f"CC[C{hand}]1(OC)CC(C)(C)CC1"),) for hand in ("@", "@@")}
        assert len(result["candidates"].query("mechanism == 'E1'")) == 4
        assert not predict_reaction(start, "CH3OH", temperature=65)["favored_groups"]
        assert generate_mechanism(start, "CH3OH", show=False)["steps"].independent_electrons.tolist() == ["pass"] * 14
