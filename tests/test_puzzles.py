import pytest
from rdkit import Chem

from organic_chemistry_toolkit import solve_synthesis_puzzle as solve


def test_missing_reagent_and_structure():
    result = solve(["CCBr", "?", "CCC(=O)O"], ["?", "nitrile hydrolysis"])
    assert result["status"] == "one match"
    assert result["steps"].reagent.tolist() == ["NaCN", "nitrile hydrolysis"]
    assert result["steps"]["product"].tolist() == ["CCC#N", "CCC(=O)O"]


def test_ambiguous_reduction_and_truncation():
    puzzle = (["CC=O", "CCO"], ["?"])
    options = ["NaBH4", "LiAlH4"]
    full = solve(*puzzle, choices=options)
    assert full["status"] == "multiple matches"
    assert set(full["steps"].reagent) == set(options)
    partial = solve(*puzzle, choices=options, max_checks=1)
    assert partial["limited"] and partial["status"] == "incomplete"
    short = solve(*puzzle, choices=options, top=1)
    assert short["limited"] and short["status"] == "multiple matches"
    assert len(short["answers"]) == 1


def test_formula_start_and_partner():
    r = solve(
        ["?", "formula:C2H4O", "CC(O)CC"],
        ["PCC", "Grignard"],
        starts=["CCCO", "CCO", "OCC"],
        partners=[None, "CC[Mg]Br"],
    )
    assert r["answers"].structures.tolist() == [("CCO", "CC=O", "CCC(C)O")]
    assert r["steps"].iloc[-1].partner == Chem.CanonSmiles("CC[Mg]Br")


def test_product_blank_and_unresolved_stereo():
    assert solve(["CCC(C)=O", "?"], ["NaBH4"])["steps"]["product"].tolist() == [
        "CCC(C)O"
    ]
    r = solve(["CCC(C)=O", "CC[C@H](C)O"], ["NaBH4"])
    assert r["status"] == "no match" and r["answers"].empty
    assert any("unspecified" in note for note in r["notes"])
    assert solve(["CC#CC", "C/C=C/C"], ["Lindlar"])["answers"].empty


@pytest.mark.parametrize(
    "structures,reagents",
    [
        (["CCO"], ["PCC"]),
        (["?", "CCO"], ["NaBH4"]),
        (["CCO", "?"], ["unknown"]),
        (["CC=O", "?"], ["Grignard"]),
    ],
)
def test_invalid_puzzle(structures, reagents):
    with pytest.raises(ValueError):
        solve(structures, reagents)
