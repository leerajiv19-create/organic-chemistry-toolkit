import pytest

from organic_chemistry_toolkit import puzzles
from organic_chemistry_toolkit import solve_synthesis_puzzle as solve


def test_convergent_reagents_share_a_check_but_not_an_answer():
    report = solve(
        ["CC=O", "?", "CC(=O)O"], ["?", "Jones"],
        choices=["LiAlH4", "NaBH4"], max_checks=3,
    )
    assert not report["limited"] and report["checks"] == 3
    assert report["answers"].reagents.tolist() == [
        ("LiAlH4", "Jones"), ("NaBH4", "Jones")
    ]
    gaps = report["inferences"]
    assert gaps.kind.tolist() == ["reagent", "structure"]
    assert gaps.position.tolist() == [1, 2]
    assert gaps.candidates.tolist() == [("LiAlH4", "NaBH4"), ("CCO",)]
    assert gaps.status.tolist() == ["multiple matches", "one match"]


def test_only_complete_chains_contribute_to_each_gap():
    report = solve(
        ["CCO", "?", "CCO"], ["?", "?"], choices=["Jones", "PCC", "NaBH4"]
    )
    # The acid from Jones passes the blank but fails the remaining arrows.
    assert report["status"] == "one match"
    assert report["inferences"].candidates.tolist() == [
        ("PCC",), ("CC=O",), ("NaBH4",)
    ]


def test_formula_retains_both_alkene_geometries_and_excludes_alkane():
    report = solve(
        ["CC#CC", "formula:C4H8", "CCCC"], ["?", "H2/Pd-C"],
        choices=["Lindlar", "Na/NH3", "H2/Pd-C"],
    )
    assert report["inferences"].candidates.tolist() == [
        ("Lindlar", "Na/NH3"), (r"C/C=C\C", "C/C=C/C")
    ]
    assert report["checks"] == 5
    assert report["steps"].substrate.tolist() == [
        "CC#CC", r"C/C=C\C", "CC#CC", "C/C=C/C"
    ]


def test_exact_clue_rejects_opposite_geometry_and_unassigned_center():
    report = solve(
        ["CC#CC", "C/C=C/C"], ["?"], choices=["Lindlar", "Na/NH3"]
    )
    assert report["inferences"].candidates.tolist() == [("Na/NH3",)]
    assert any("conflicting stereochemistry" in note for note in report["notes"])
    unresolved = solve(["CCC(C)=O", "CC[C@H](C)O"], ["?"], choices=["NaBH4"])
    assert unresolved["inferences"].status.tolist() == ["no match"]
    assert unresolved["inferences"].candidates.tolist() == [()]
    assert any("unspecified" in note for note in unresolved["notes"])


@pytest.mark.parametrize(
    "limits, expected", [({"top": 1}, "multiple matches"), ({"max_checks": 2}, "incomplete")]
)
def test_truncation_never_proves_uniqueness(limits, expected):
    report = solve(
        ["CC=O", "?", "CC(=O)O"], ["?", "Jones"],
        choices=["LiAlH4", "NaBH4"], **limits,
    )
    assert report["limited"] and len(report["answers"]) == 1
    assert report["inferences"].status.tolist() == [expected, "incomplete"]


def test_reused_prediction_must_satisfy_new_clue():
    report = solve(
        ["CC=O", "?", "CC=O", "CC(=O)O"], ["NaBH4", "PCC", "NaBH4"],
        max_checks=2,
    )
    assert report["status"] == "no match"
    assert report["inferences"].candidates.tolist() == [()]
    assert "No candidate passed arrow 3." in report["notes"]


def test_incomplete_predictions_never_supply_gap_values(monkeypatch):
    original = puzzles._predict

    def partial(substrate, op, partner):
        rows, incomplete = original(substrate, op, partner)
        return rows, incomplete or op == "Lindlar"

    monkeypatch.setattr(puzzles, "_predict", partial)
    report = solve(
        ["formula:C4H6", "?"], ["?"], starts=["CCO", "CC#CC"],
        choices=["Lindlar", "Na/NH3"],
    )
    assert report["status"] == "incomplete"
    assert report["inferences"].candidates.tolist() == [
        ("CC#CC",), ("Na/NH3",), ("C/C=C/C",)
    ]
    assert set(report["inferences"].status) == {"incomplete"}
