import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("reagent,halide", [("Cl2", "Cl"), ("Br2", "Br")])
def test_methanol_regioselectivity_and_electron_balance(reagent, halide):
    result = kit.generate_mechanism("CC=C", reagent, solvent="MeOH", show=False)
    rows = result["candidates"]
    assert set(rows.mechanism) == {"halogenation", "haloether"}
    assert set(rows[rows["rank"] == "favored"].products) == {
        (Chem.MolToSmiles(Chem.MolFromSmiles(f"CO[C{tag}H](C)C{halide}")),) for tag in ("@", "@@")
    }
    steps = result["steps"]
    assert steps.path.nunique() == len(rows) == 6
    for path, group in steps.groupby("path"):
        candidate = rows.iloc[path - 1]
        assert len(group) == (3 if candidate.mechanism == "haloether" else 2)
        assert group.charge.eq(0).all() and group.electrons.nunique() == 1
        assert "bond" in group.iloc[0].arrow_guide
        assert candidate.products[0] in group.iloc[-1].after.split(".")


def test_anti_opening_and_reconstruction_require_correct_geometry():
    target = "CO[C@@H](C)[C@@H](C)Br"
    trans, cis = "C/C=C/C", "C/C=C\\C"
    for alkene, expected in ((trans, True), (cis, False)):
        prediction = kit.predict_reaction(alkene, "Br2", solvent="methanol")
        assert ((target,) in prediction["favored_groups"]) == expected
        route = kit.plan_retrosynthesis(target, [alkene], max_steps=1, forward_depth=0,
                                       stock_only=True, show=False)
        assert bool(route["found"]) == expected
    assert not kit.plan_retrosynthesis(target, [trans], max_steps=1, carbon_stock=True,
                                       show=False)["found"]  # methanol supplies a carbon


def test_water_opens_bridge_without_methyl():
    r = kit.generate_mechanism("CC=C", "Br2", solvent="water", show=False)
    assert set(r["candidates"].mechanism) == {"halohydrin"}
    assert r["steps"].groupby("path").size().tolist() == [3] * 4


def test_solvent_capture_does_not_choose_between_two_alkenes():
    result = kit.predict_reaction("C=CCCC=C", "Cl2", solvent="MeOH")
    assert not result["candidates"].empty and not result["favored_groups"]
