import pytest
from rdkit import Chem

import organic_chemistry_toolkit as k


@pytest.mark.parametrize("end,attack,product", [
    ("[C@@H]3[C@H]2O3", 10, "[C@@H](O)[C@@H]2C#N"),
    ("[C@H]3[C@@H]2O3", 9, "[C@@H](C#N)[C@@H]2O"),
])
def test_locked_chair_opening(end, attack, product):
    core = "C[C@@]12CCCC[C@H]1CC"
    substrate = core + end
    expected = Chem.CanonSmiles(core + product)
    report = k.generate_mechanism(substrate, "NaCN", show=False)
    steps = report["steps"]
    assert steps["rank"].tolist() == ["favored"] * 2 + ["alternative"] * 2
    assert steps.iloc[0].transfers == [(12, (12, attack)), ((attack, 11), 11)]
    assert steps.iloc[2].transfers[0] == (12, (12, 19 - attack))
    assert expected in [Chem.CanonSmiles(s) for s in steps.iloc[1].after.split(".")]
    for _, path in steps.groupby("path"):
        assert "[O-]" in path.iloc[0].after == path.iloc[1].before
        assert path.verified.all() and path.electrons.nunique() == 1
        assert all(k.check_balance([r.before], [r.after])["balanced"] for r in path.itertuples())

    mol = Chem.MolFromSmiles(substrate)
    reordered = Chem.MolToSmiles(mol, rootedAtAtom=11, canonical=False)
    assert k.predict_reaction(reordered, "NaCN")["favored"] == (expected,)


@pytest.mark.parametrize("substrate", [
    "C[C@H]1[C@H](CC)O1",                   # flexible
    "C[C@@]12CCCC[C@@H]1CC[C@@H]3[C@H]2O3",  # cis fusion
    "CC12CCCC[C@H]1CC[C@@H]3[C@H]2O3",       # incomplete junction
    "C[C@@]12CCCC[C@H]1CCC3C2O3",            # unknown oxygen face
])
def test_no_locked_chair_preference(substrate):
    report = k.generate_mechanism(substrate, "NaCN", show=False)
    assert report["status"] == "unranked"
    assert len(report["steps"]) == 4


def test_terminal_azide_opening_preserves_other_center():
    steps = k.generate_mechanism("C[C@H]1CO1", "NaN3", show=False)["steps"]
    assert len(steps) == 2
    assert steps.iloc[0].transfers == [(4, (4, 2)), ((2, 3), 3)]
    # The ring digit precedes C in the input: keep the order methyl, O, CH2.
    expected = Chem.CanonSmiles("C[C@H](O)CN=[N+]=[N-]")
    assert expected in [Chem.CanonSmiles(s) for s in steps.iloc[-1].after.split(".")]
