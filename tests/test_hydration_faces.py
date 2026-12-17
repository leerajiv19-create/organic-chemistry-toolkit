import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


def _product(smiles):
    return (Chem.MolToSmiles(Chem.MolFromSmiles(smiles)),)


def test_hydride_migration_competes_with_direct_water_capture():
    report = predict_reaction("C=CC(C)CC", "H2O/H+", "water")
    rows = report["candidates"]
    assert set(rows.products) == {
        _product("CCC(O)(C)CC"), _product("CCC(C)C(O)C"), _product("CCC(C)CCO"),
    }
    assert report["status"] == "unranked" and not report["favored_groups"]
    assert set(rows.formula) == {("C6H14O",)}
    shifted = rows[rows.products == _product("CCC(O)(C)CC")].iloc[0]
    assert "1,2 hydride shift" in shifted.selectivity
    assert shifted.sites[3] == (0, 2) and shifted.sites[1] == (0, 1)


def test_migration_erases_donor_configuration_only_on_shifted_branch():
    report = predict_reaction("CCC[C@H](C)C=C", "H3O+")
    assert set(report["candidates"].products) == {
        _product("CCCC(O)(C)CC"), _product("CCC[C@H](C)C(O)C"), _product("CCC[C@H](C)CCO"),
    }


@pytest.mark.parametrize("substrate,medium", [
    ("C=CC(C)CC", "methanol"), ("C=CC(C)CCO", "water"), ("C=CC(C)C=C", "water"),
    ("C=CC(C)C(C)C", "water"), ("C=CC1CCCCC1", "water"), ("C=C[13CH](C)CC", "water"),
    ("CC=CC(C)CC", "water"), ("C=CC(C)(C)C", "water"),
])
def test_hydration_shift_scope(substrate, medium):
    rows = predict_reaction(substrate, "H2O/H+", medium)["candidates"]
    assert "alkene hydration with hydride shift" not in set(rows.template)


@pytest.mark.parametrize("ring", ["1CCC2CCCCC2C1", "1CC[C@H]2CCCC[C@@H]2C1"])
def test_exocyclic_hydration_preserves_junctions_and_both_faces(ring):
    report = predict_reaction("C=C" + ring, "H2O/H+", "water")
    faces = {_product(f"C[{tag}]1(O){ring[1:]}") for tag in ("C@", "C@@")}
    assert report["favored"] is None
    assert set(report["favored_groups"]) == faces
    rows = report["candidates"]
    assert set(rows.products) == faces | {_product("OCC" + ring)}
    assert set(rows.formula) == {("C11H20O",)}


def _replay(substrate):
    report = generate_mechanism(substrate, "H2O/H+", "water", show=False)
    rows, steps = report["candidates"], report["steps"]
    assert set(steps.path) == {1, 2, 3} and len(rows) == 3
    assert steps.verified.all() and steps.electrons.nunique() == 1 and set(steps.charge) == {1}
    for path, group in steps.groupby("path"):
        assert group.after.tolist()[:-1] == group.before.tolist()[1:]
        final = Chem.MolToSmiles(Chem.MolFromSmiles(group.after.iloc[-1])).split(".")
        assert sorted(final) == sorted(["O", "[OH3+]", *rows.iloc[path - 1].products])
    return rows, steps


@pytest.mark.parametrize("chain", ["CCC(C)", "CCC[C@H](C)", "CCC[C@@H](C)"])
def test_shift_replay_tracks_the_donor_hydrogen(chain):
    rows, steps = _replay(chain + "C=C")
    assert set(rows.products) == {
        _product(chain + "C(O)C"), _product(chain + "CCO"),
        _product("CCCC(O)(C)CC" if "@" in chain else "CCC(O)(C)CC"),
    }
    migration, = steps[steps.action.str.contains("hydride shift")].itertuples()
    sites = rows.iloc[migration.path - 1].sites
    donor, acceptor = sites[3][1], sites[1][1]
    ((source, hydrogen), (target, transferred)), = migration.transfers
    assert (source, target, transferred) == (donor, acceptor, hydrogen)
    assert "@" not in migration.after
    attack = steps[(steps.path == migration.path) & (steps.step == 3)].iloc[0]
    mapped = Chem.MolFromSmiles(attack.mapped_before, sanitize=False)
    atoms = {a.GetAtomMapNum() - 1: a for a in mapped.GetAtoms()}
    assert atoms[hydrogen].GetAtomicNum() == 1
    assert atoms[hydrogen].GetNeighbors()[0].GetAtomMapNum() == acceptor + 1
    assert atoms[donor].GetFormalCharge() == 1
    assert attack.transfers[0][1][1] == donor


@pytest.mark.parametrize("ring", [
    "1CCC2CCCCC2C1", "1CC[C@H]2CCCC[C@@H]2C1", "1CC[C@@H]2CCCC[C@H]2C1",
])
def test_water_attack_sets_only_the_new_face_before_deprotonation(ring):
    rows, steps = _replay("C=C" + ring)
    assert set(rows[rows["rank"] == "favored"].products) == {
        _product(f"C[{tag}]1(O){ring[1:]}") for tag in ("C@", "C@@")
    }
    assert set(rows[rows["rank"] == "alternative"].products) == {_product("OCC" + ring)}
    favored = steps[steps["rank"] == "favored"]
    assert favored[favored.step == 1].after.nunique() == 1
    for attack in favored[favored.step == 2].itertuples():
        fragments = Chem.MolToSmiles(Chem.MolFromSmiles(attack.after)).split(".")
        alcohol, = rows.iloc[attack.path - 1].products
        assert _product(alcohol.replace("O", "[OH2+]"))[0] in fragments
