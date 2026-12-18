"""Offline checks for the private screen, without experimental files."""

import pytest

from organic_chemistry_toolkit._experimental_rank import _REAGENTS, _SOLVENTS, _rank_ligands


def test_screen_choices_and_comparison_accounting():
    assert len(_SOLVENTS) * len(_REAGENTS) == 32
    for solvent in _SOLVENTS:
        for reagent in _REAGENTS:
            rows = _rank_ligands(solvent, reagent)
            assert len(rows) == len({r["ligand"] for r in rows}) == 12
            assert sum(r["points"] for r in rows) == 12 * 66 * 2
            assert all(a["points"] >= b["points"] for a, b in zip(rows, rows[1:]))


def test_context_and_tied_leaders():
    assert _rank_ligands("THF", "K3PO4")[0] == {"rank": 1, "ligand": "CataCXium A", "points": 220}
    assert _rank_ligands("THF", "NaOH")[0]["ligand"] == "P(Ph)3"
    tied = _rank_ligands("MeCN", "K3PO4")
    assert [r["rank"] for r in tied[:3]] == [1, 1, 3]
    assert {r["ligand"] for r in tied[:2]} == {"AmPhos", "P(Ph)3"}


@pytest.mark.parametrize("choices", [("THF_V2", "NaOH"), ("THF", "NaCl"), ("MeOH", None)])
def test_no_extrapolation_or_missing_reagent_substitution(choices):
    with pytest.raises(ValueError, match="Choose solvent"):
        _rank_ligands(*choices)
