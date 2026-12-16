import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


def test_single_electron_propagation_compared_to_polar_hbr():
    substrate = "C=C(C)C"
    r = k.generate_mechanism(substrate, "HBr/ROOR", show=False)
    assert r["candidates"].products.tolist() == [("CC(C)CBr",), ("CC(C)(C)Br",)]
    assert r["candidates"]["rank"].tolist() == ["favored", "alternative"]
    for _, steps in r["steps"].groupby("path"):
        assert steps.electrons_per_arrow.tolist() == [1, 1]
        assert steps.transfers.map(len).tolist() == [3, 3]
        assert steps.charge.tolist() == [0, 0] and steps.electrons.nunique() == 1
        assert steps.iloc[0].after == steps.iloc[1].before
        assert all(k.check_balance([s.before], [s.after])["balanced"] for s in steps.itertuples())
        for state, element in zip([steps.iloc[0].before, *steps.after], ["Br", "C", "Br"]):
            assert [a.GetSymbol() for a in Chem.MolFromSmiles(state).GetAtoms()
                    if a.GetNumRadicalElectrons()] == [element]
    polar = k.generate_mechanism(substrate, "HBr", show=False)
    assert polar["candidates"].iloc[0].products == ("CC(C)(C)Br",)
    assert set(polar["steps"].electrons_per_arrow) == {2}
    assert k.predict_reaction("C=CC=C", "HBr/ROOR")["favored"] is None


@pytest.mark.parametrize("start,acid,step,goal", [
    ("C=CC(C)C", "HCl", "hydride shift", "CCC(C)(C)Cl"),
    ("C=CC(C)(C)C", "HBr", "methyl shift", "CC(C)C(C)(C)Br"),
])
def test_shift_and_direct_capture_kept_separate(start, acid, step, goal):
    report = k.generate_mechanism(start, acid, show=False)
    assert report["status"] == "unranked"
    steps = report["steps"]
    shift = steps[steps.action.str.contains(step)].iloc[0]
    path = steps[steps.path == shift.path]
    assert len(path) == 3 and steps.path.nunique() == 3
    assert path.verified.all() and path.after.tolist()[:-1] == path.before.tolist()[1:]
    assert Chem.CanonSmiles(path.iloc[-1].after) == Chem.CanonSmiles(goal)
    assert not k.predict_reaction(start, "HBr/ROOR")["candidates"].template.str.contains("shift").any()


def test_alcohol_ionization_is_a_possible_path_only():
    report = k.generate_mechanism("CC[C@@H](O)C", "HBr", show=False)
    assert report["status"] == "unranked"
    steps = report["steps"]
    assert steps.verified.tolist() == [True] * 3
    assert "[CH+]" in steps.iloc[1].after
    assert "CCC(C)Br" in steps.iloc[2].after.split(".")


def test_bridge_expansion_and_capture_are_one_step_after_ionization():
    s = "CC12OC1CC1CC2C1(C)C"
    steps = k.generate_mechanism(s, "HBr", show=False)["steps"]
    assert steps.verified.tolist() == [True] * 3
    assert "[C+]" in steps.iloc[1].after
    assert len(steps.iloc[2].transfers) == 2
    assert Chem.CanonSmiles(steps.iloc[2].after) == Chem.CanonSmiles("CC12CC(CC1O)C(C)(C)C2Br")
    assert k.predict_reaction("C[C@]12OC1CC1CC2C1(C)C", "HBr")["candidates"].empty
    assert k.predict_reaction(s, "HCl")["candidates"].empty


def test_solvolysis_competition_and_benzylic_shift():
    s = "CCC(c1ccccc1)C(Cl)C"
    assert k.predict_reaction(s, "MeOH")["favored"] == ("CCC(CC)(OC)c1ccccc1",)
    assert k.predict_reaction(s, "MeOH", temperature=70)["favored"] is None
    r = k.generate_mechanism("CC(C)C(Br)CC", "H2O", show=False)
    assert set(r["steps"].mechanism) == {"E1", "SN1", "water hydride shift capture"}
    assert r["steps"].verified.all() and r["status"] == "unranked"


def test_aryl_coupling_and_crowded_acetylation():
    assert k.predict_reaction("Brc1ccccc1", "Gilman", second="CCC[Cu-]CCC")[
        "candidates"].products.tolist() == [("CCCc1ccccc1",)]
    for s, cu in [("Clc1ccccc1", "C[Cu-]C"), ("Brc1ccccc1", "C[Cu-]CC"),
                  ("Oc1ccc(Br)cc1", "C[Cu-]C"), ("Ic1ccccc1", "CC(C)[Cu-]C(C)C")]:
        assert not k.reaction_outcomes(s, "Gilman substitution", cu)["outcomes"]
    assert k.predict_reaction("CC(C)c1ccccc1", "Ac2O/AlCl3")["favored"] == ("CC(=O)c1ccc(C(C)C)cc1",)
    assert len(k.reaction_outcomes("Cc1ccccc1", "Friedel-Crafts acetylation")["major_outcomes"]) == 2
