import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize(
    "s,key,mechanisms",
    [
        ("CC(Br)CC", "NaOEt", ["E2", "E2", "SN2"]),
        ("CC(C)(C)Br", "water", ["SN1"] * 3 + ["E1"] * 2),
        ("CC=C", "HBr", ["polar addition"] * 4),
        ("CC=C", "H3O+", ["polar addition"] * 6),
        ("C[C@H]1CCCC[C@@H]1Br", "KOtBu", ["E2"]),
    ],
)
def test_conservation(s, key, mechanisms):
    report = octk.generate_mechanism(s, key, temperature=80, show=False)
    steps = report["steps"]
    assert steps.mechanism.tolist() == mechanisms
    for _, path in steps.groupby("path"):
        assert path.electrons.nunique() == path.charge.nunique() == 1
        assert path.after.tolist()[:-1] == path.before.tolist()[1:]
        for row in path.itertuples():
            assert octk.check_balance([row.before], [row.after])["balanced"]
            if row.mechanism == "E2":
                assert len(row.transfers) == 3
            if row.mechanism == "SN1" and row.step == 1:
                assert "[C+]" in row.after


@pytest.mark.parametrize(
    "key,group",
    [
        ("NaN3", "N=[N+]=[N-]"),
        ("NaSH", "S"),
        ("NaOH", "O"),
        ("NaOMe", "OC"),
        ("NaOAc", "OC(=O)C"),
        ("NaCN", "C#N"),
    ],
)
def test_backside_attack(key, group):
    rows = octk.generate_mechanism("C[C@H](Br)CC", key, show=False)["steps"]
    row = rows[rows.mechanism == "SN2"].iloc[0]
    assert Chem.MolToSmiles(Chem.MolFromSmiles(f"C[C@@H]({group})CC")) in row.after.split(".")
    assert len(row.transfers) == 2 and row.charge == -1 and "[Br-]" in row.after


def test_unsupported():
    assert octk.generate_mechanism("CCO", "NaOH", show=False)["status"] == "no mechanism"
    report = octk.generate_mechanism("CC=C", "mCPBA", show=False)
    assert report["status"] == "no mechanism" and report["steps"].empty
    assert not report["candidates"].empty


@pytest.mark.parametrize(
    "formula,h,c,ir,want",
    [
        (
            "C4H8O2",
            [(4.12, "quartet", 2), (2.05, "singlet", 3), (1.25, "triplet", 3)],
            [171, 60, 14, 21],
            [1740],
            "CCOC(C)=O",
        ),
        (
            "C4H8O2",
            [(1.15, "t", 3), (2.32, "q", 2), (3.68, "s", 3)],
            [9, 28, 52, 174],
            [1740],
            "CCC(=O)OC",
        ),
        ("C3H6O", [(2.1, "s", 6)], [30, 205], [1715], "CC(C)=O"),
        ("C2H6O", [(3.3, "s", 6)], [58], None, "COC"),
        ("C2H6O", None, None, [3400], "CCO"),
        ("C3H8O", [(1.2, "d", 6), (4, "sept", 1), (2, "exchange", 1)], [25, 65], [3300], "CC(C)O"),
    ],
)
def test_spectra(formula, h, c, ir, want):
    r = octk.solve_spectra(formula, h, c, ir, top=1)
    assert r["leaders"] == [want] and r["status"] == "best fit"
    assert r["assignments"].penalty.sum() == 0
    for _, group in r["assignments"].query("spectrum != 'IR'").groupby("spectrum"):
        assert group.atoms.is_unique


def test_scoped_search():
    r = octk.solve_spectra("C4H10O", ir=[2950], top=1)
    assert r["status"] == "tie" and len(r["leaders"]) == 7
    r = octk.solve_spectra("C6H6", [(7.3, "m", 6)], [128], candidates=["C1=CC=CC=C1", "c1ccccc1", "CC"])
    assert r["searched"] == 1 and r["rejected"] == ["CC"]
    assert octk.solve_spectra("C2H6O", c_nmr=[55, 65, 90])["status"] == "conflicts"
    assert octk.solve_spectra("C3H8", ir=[2900], candidates=["CC"])["status"] == "no candidates"


@pytest.mark.parametrize(
    "kwargs", [{}, {"h_nmr": [(2, "s", 0)]}, {"ir": [-1]}, {"c_nmr": [float("nan")]}, {"h_nmr": ["x"]}]
)
def test_invalid_spectra(kwargs):
    with pytest.raises(ValueError):
        octk.solve_spectra("C2H6O", **kwargs)
    with pytest.raises(ValueError):
        octk.solve_spectra("C10H8", ir=[1600])  # fused rings are outside automatic search
