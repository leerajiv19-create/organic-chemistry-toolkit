"""Supplied drawings, not blind recognition. See benchmarks/v1120/chemistry.md."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


def _set(*smiles):
    return {(Chem.CanonSmiles(s),) for s in smiles}


def _replay(start, reagent, **conditions):
    report = k.generate_mechanism(start, reagent, show=False, **conditions)
    rows, steps = report["candidates"], report["steps"]
    assert set(steps.path) == set(range(1, len(rows) + 1))
    assert steps.verified.all() and steps.electrons.nunique() == steps.charge.nunique() == 1
    for path, group in steps.groupby("path"):
        assert group.after.tolist()[:-1] == group.before.tolist()[1:]
        assert all(k.check_balance([r.before], [r.after])["balanced"] for r in group.itertuples())
        final = Chem.CanonSmiles(group.iloc[-1].after).split(".")
        assert rows.iloc[path - 1].products[0] in final
    return report, rows, steps


@pytest.mark.parametrize("start", ["C=CC(C)(C)C", "CC(C)(C)C=C"])
def test_f10_4a_direct_faces_and_methyl_migration(start):
    report, rows, steps = _replay(start, "HCl", enumerate_faces=True)
    assert report["status"] == "unranked"
    formal = rows.assessment == "mechanistically unfavorable"
    assert set(rows[formal].products) == _set("CC(C)(C)CCCl")
    assert set(rows[~formal].products) == _set(
        "C[C@H](Cl)C(C)(C)C", "C[C@@H](Cl)C(C)(C)C", "CC(C)C(C)(C)Cl"
    )
    assert rows.stereo.str.contains("equal amounts").sum() == 2
    assert set(rows.formula) == {("C6H13Cl",)}
    migration, = steps[steps.action.str.contains("methyl shift")].itertuples()
    sites = rows.iloc[migration.path - 1].sites
    donor, acceptor, methyl = (sites[i][1] for i in (3, 1, 4))
    assert migration.transfers == [((donor, methyl), (acceptor, methyl))]
    capture = steps[steps.path == migration.path].iloc[-1]
    assert capture.transfers[0][1][1] == donor


def test_bruice_248_hydride_and_249_no_adjacent_branch():
    _, rows, steps = _replay("C=CC(C)C", "HBr", solvent="CHCl3", enumerate_faces=True)
    assert set(rows[rows["rank"] == "favored"].products) == _set("CCC(C)(C)Br")
    assert set(rows[rows.assessment == "minor candidate"].products) == _set(
        "C[C@H](Br)C(C)C", "C[C@@H](Br)C(C)C")
    assert steps.action.str.contains("hydride shift").sum() == 1
    for s, reagent in [("C=CCC(C)C", "HBr"), ("C=CC(C)C", "HBr/ROOR")]:
        assert not k.predict_reaction(s, reagent, enumerate_faces=True)["candidates"].template.str.contains("shift").any()


def test_hydride_donor_configuration_lost_only_on_shift():
    report, rows, steps = _replay("C=C[C@H](C)CCC", "HCl", enumerate_faces=True)
    assert not any("equal amounts" in note for note in report["notes"])
    assert set(rows.products) == _set(
        "ClCC[C@H](C)CCC", "C[C@H](Cl)[C@H](C)CCC", "C[C@@H](Cl)[C@H](C)CCC",
        "CC[C@](Cl)(C)CCC", "CC[C@@](Cl)(C)CCC")
    assert not steps[steps.step == 3].before.str.contains("@").any()


def test_resolving_faces_preserves_pathway_preference_without_picking_a_face():
    report = k.predict_reaction("C=CC(C)CCC", "HBr", "CHCl3", enumerate_faces=True)
    assert report["favored"] is None
    assert set(report["favored_groups"]) == _set("CC[C@](Br)(C)CCC", "CC[C@@](Br)(C)CCC")


@pytest.mark.parametrize("start,goal", [
    ("CC(C)[C@@H]1[C@@](C)(CC)O1", "CC(C)[C@H](C)[C@@](C)(CC)O"),
    ("CC(C)[C@H]1[C@](C)(CC)O1", "CC(C)[C@@H](C)[C@](C)(CC)O"),
])
def test_f10_4g_backside_methyl_transfer_and_mirror(start, goal):
    report, rows, steps = _replay(start, "Me2Cu(CN)Li2", solvent="THF")
    assert report["status"] == "unranked" and set(rows.products) == _set(goal)
    assert rows.formula.tolist() == [("C9H20O",)]
    opening, workup = steps.itertuples()
    assert opening.transfers == [((9, 10), (9, 3)), ((3, 8), 8)]
    assert "[O-]" in opening.after and workup.transfers[0][0] == 8
    assert sorted(Chem.CanonSmiles(workup.after).split(".")) == sorted(
        map(Chem.CanonSmiles, (goal, "C[Cu]", "[C-]#N", "O")))


@pytest.mark.parametrize("substrate,medium", [
    ("CC1CO1", "water"), ("CC1CO1", "MeOH"), ("OCC1CO1", ""), ("CC1OC1C", ""),
    ("CC1CO1.CC1CO1", ""), ("CC1CC1", ""), ("C=CC1CO1", ""), ("C[13CH]1CO1", ""),
    ("CC[C@@H]1[C@@H](CO)O1", ""),  # Clayden 41.3: free OH and a different reagent.
])
def test_cuprate_scope(substrate, medium):
    assert k.predict_reaction(substrate, "Me2Cu(CN)Li2", medium)["candidates"].empty
