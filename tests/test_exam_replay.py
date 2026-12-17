"""Public selected-path replay and disagreement controls for the exam panel."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import check_balance, generate_mechanism, predict_reaction


@pytest.mark.parametrize("substrate,key,partner,paths,length", [
    ("C[C@@]12C=CCC[C@H]1CCCC2", "ICH2ZnI/ether", None, 2, 1),
    ("C/C=C\\C", "ICH2ZnI/ether", None, 1, 1),
    ("C/C=C/C", "ICH2ZnI/ether", None, 2, 1),
    ("COc1ccc([N+](=O)[O-])cc1", "Br2/FeBr3", None, 2, 2),
    ("CCCC=O", "primary amine/H+", "CN", 2, 6),
    ("c1ccoc1", "Furan [4+2]", r"N#C/C=C(\C#N)C", 4, 1),
    ("o1cccc1", "Furan [4+2]", "N#C/C=C(/C#N)C", 4, 1),
    ("C[C@H](O)CC", "MsCl/base", None, 1, 2),
])
def test_selected_replay(substrate, key, partner, paths, length):
    for path in range(1, paths + 1):
        report = generate_mechanism(substrate, key, second=partner, path_number=path, show=False)
        steps = report["steps"]
        assert len(report["candidates"]) == paths
        assert steps.path.tolist() == [path] * length
        assert steps.after.tolist()[:-1] == steps.before.tolist()[1:]
        for step in steps.itertuples():
            assert step.verified and check_balance([step.before], [step.after])["balanced"]
        expected, = report["candidates"].iloc[path-1].products
        fragments = {Chem.CanonSmiles(s) for s in steps.after.iloc[-1].split(".")}
        assert Chem.CanonSmiles(expected) in fragments
        if key == "Br2/FeBr3":
            assert "[CH+]" in steps.after.iloc[0] or "[C+]" in steps.after.iloc[0]
            assert "Br" in fragments
        elif key == "ICH2ZnI/ether":
            assert Chem.CanonSmiles("I[Zn]I") in fragments
        elif key == "MsCl/base":
            assert Chem.CanonSmiles("C[C@H](OS(C)(=O)=O)CC") in fragments


@pytest.mark.parametrize("key,halide", [("HCl", "Cl"), ("HBr", "Br")])
def test_aqueous_capture_is_competitive_even_with_formula_hint(key, halide):
    report = generate_mechanism("C1=CCCCC1", key, "water", show=False)
    assert report["status"] == "unranked"
    assert set(report["candidates"].products) == {("OC1CCCCC1",), (halide+"C1CCCCC1",)}
    starts = report["steps"].query("step == 1")
    assert len(starts) == 2 and starts.after.nunique() == 1
    for formula in ("C6H11"+halide, "C6H12O"):
        filtered = generate_mechanism("C1=CCCCC1", key, "H2O", product_formula=formula, show=False)
        assert filtered["status"] == "unranked"
        assert filtered["steps"].before.iloc[0] == starts.before.iloc[0]
    assert ("OC1CCCCC1",) not in set(predict_reaction("C1=CCCCC1", key)["candidates"].products)


def test_replay_scope_and_carbon_count():
    assert generate_mechanism("c1ccncc1", "Br2/FeBr3", show=False)["steps"].empty
    assert generate_mechanism("CCO", "MsCl/base", "water", show=False)["steps"].empty
    rows = predict_reaction("CCCCO", "PBr3 then Mg then carbonyl", "ether",
                            second="O=Cc1ccccc1")["candidates"]
    assert len(rows) == 2 and all("both carbon skeletons joined" in s for s in rows.verification)
