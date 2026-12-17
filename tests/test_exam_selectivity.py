import pytest
from rdkit import Chem

from organic_chemistry_toolkit import check_balance, generate_mechanism, predict_reaction


@pytest.mark.parametrize("number", [True, 0, -1, 1.5, 9, "1"])
def test_path_number_must_identify_a_real_candidate(number):
    with pytest.raises(ValueError, match="one-based path"):
        generate_mechanism("CC1=CCCC=C1", "HCl (kinetic)", path_number=number, show=False)


@pytest.mark.parametrize("reagent", ["HCl (kinetic)", "HCl (cold)", "HCl/FeCl3"])
def test_allylic_routes_replay_both_faces_and_distinct_transfers(reagent):
    flow = generate_mechanism("CC1=CCCC=C1", reagent, show=False)
    assert flow["status"] == ("ranked" if reagent == "HCl (kinetic)" else "unranked")
    steps = flow["steps"]
    assert len(steps) == 16 and steps.path.nunique() == 8
    assert len(set(flow["candidates"].products)) == 6
    for n, pair in steps.groupby("path"):
        row = flow["candidates"].iloc[n-1]
        first, last = pair.itertuples()
        assert first.after == last.before
        assert "[Cl-]" in first.after
        assert check_balance([first.before], [first.after])["balanced"]
        assert check_balance([last.before], [last.after])["balanced"]
        assert Chem.CanonSmiles(last.after) == row.products[0]
        remote = row.template.startswith("conjugated diene")
        assert len(last.transfers) == (2 if remote else 1)
        assert last.transfers[-1][1][1] == row.sites[4 if remote else 1][1]
        assert ("1,4 addition" if remote else "1,2 addition") in last.action
    assert (steps["rank"] == "favored").sum() == (4 if reagent == "HCl (kinetic)" else 0)


@pytest.mark.parametrize("acid,medium", [("HCl", "CHCl3"), ("HBr", "CH2Cl2")])
def test_equivalent_methyl_donors_only(acid, medium):
    s = "CC(C)(C)C=C"
    report = predict_reaction(s, acid, solvent=medium)
    assert report["favored"] == (Chem.CanonSmiles(f"CC(C)C(C)(C){acid[1:]}"),)
    assert len(report["candidates"]) == 3
    assert "methyl C[" in report["candidates"].iloc[0].selectivity
    assert not predict_reaction("C=CC(C)(C)CC", acid, solvent=medium)["favored_groups"]
    assert not predict_reaction(s, acid, solvent=medium, temperature=70)["favored_groups"]
    for other in ("", "water", "MeOH"):
        assert not predict_reaction(s, acid, solvent=other)["favored_groups"]


def test_aldimine_comparison_is_not_a_ranking():
    report = predict_reaction("CCCC=O", "primary amine/H+", second="CN")
    assert not report["favored_groups"]
    for row in report["candidates"].itertuples():
        mol = Chem.MolFromSmiles(row.products[0])
        bond = next(b for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
        assert ("opposite sides" if bond.GetStereo() == Chem.BondStereo.STEREOE else "same side") in row.stereo
    for carbonyl, amine in [("CCC(C)=O", "CN"), ("CC(C)C=O", "CN"), ("CCCC=O", "CCN")]:
        other = predict_reaction(carbonyl, "primary amine/H+", second=amine)
        assert not other["candidates"].stereo.str.contains("N-methyl").any()


@pytest.mark.parametrize("start,acid,product", [
    ("CC(C)(C)C=C", "HBr", "CC(C)C(C)(C)Br"), ("C=CC(C)C", "HCl", "CCC(C)(C)Cl"),
])
def test_course_route_does_not_assert_kinetic_preference(start, acid, product):
    report = predict_reaction(start, acid)
    path, = [r.Index+1 for r in report["candidates"].itertuples() if r.products == (product,)]
    assert any(f"use path {path} ({product})" in note for note in report["notes"])
    assert not report["favored_groups"]
    for s, reagent, medium in [(start, acid, "water"), (start, "HBr/ROOR", ""),
                                ("C=CCC(C)C", acid, ""), ("C=CC(C)(C)CC", acid, "")]:
        assert not any("Course model:" in n for n in predict_reaction(s, reagent, medium)["notes"])
