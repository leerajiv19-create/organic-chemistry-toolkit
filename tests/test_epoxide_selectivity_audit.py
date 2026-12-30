"""Named HBr opening and reagent-based HX predictions agree on site ambiguity."""

import pytest

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize("source,terminal,substituted", [
    ("CC1CO1", "CC(O)C{}", "CC({})CO"),
    ("C[C@H]1CO1", "C[C@H](O)C{}", "C[C@@H]({})CO"),
    ("CC1(C)CO1", "CC(C)(O)C{}", "CC(C)({})CO"),
])
@pytest.mark.parametrize("halide", ["Br", "Cl"])
def test_terminal_hx_opening(source, terminal, substituted, halide):
    expected = {(product.format(halide),) for product in (terminal, substituted)}
    prediction = octk.predict_reaction(source, "H" + halide, solvent="ether")
    assert set(prediction["candidates"].products) == expected
    assert prediction["status"] == "unranked"
    assert not prediction["favored_groups"] and not prediction["minor_groups"]

    if halide == "Br":
        for major_only in (False, True):
            named = octk.reaction_outcomes(source, "epoxide bromide opening", major_only=major_only)
            assert set(named["outcomes"]) == expected
            assert not named["major_outcomes"]
            assert {row["label"] for row in named["ranked_outcomes"]} == {"unranked"}
            assert "does not establish a major product" in named["selectivity"]
