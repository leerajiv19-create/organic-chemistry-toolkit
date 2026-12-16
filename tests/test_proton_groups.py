"""1H suggestions versus known line patterns and a local labelled scan."""

from pathlib import Path

import pandas as pd
import pytest

from organic_chemistry_toolkit._proton_groups import _groups
from organic_chemistry_toolkit._spectrum_image import _digitize, _page


def _table(positions, heights):
    return pd.DataFrame(dict(position=positions, height=heights,
                             pixel=range(100, 100 + 10 * len(positions), 10)))


def test_spacing_breaks_before_close_single_and_preserves_reverse_axis():
    table = _table([1.28, 1.30, 1.32, 3.75, 3.82, 3.84, 3.86, 3.88],
                   [.5, 1, .5, .7, .2, .6, .6, .2])
    groups = _groups(table.iloc[::-1])
    assert [g["position"] for g in groups] == pytest.approx([3.85, 3.75, 1.30])
    assert [g["splitting"] for g in groups] == ["q", "?", "t"]
    assert all(g["area"] is None and not g["exclude"] for g in groups)
    assert _groups(table.iloc[:0]) == []


def test_irregular_spacing_unequal_heights_and_mixed_bracket():
    table = _table([8, 7.98, 7.94, 6, 5.96, 3, 2.8], [.3, .6, .3, .1, .8, .4, .4])
    groups = _groups(table, brackets=[(150, 160, 1.85)])
    assert [g["splitting"] for g in groups] == ["?", "?", "?"]
    assert [g["area"] for g in groups] == [None, None, 1.85]
    assert groups[-1]["lines"] == (3., 2.8)
    assert len(_groups(table, max_gap=.01)) == 7
    with pytest.raises(ValueError, match="non-overlapping"):
        _groups(table, brackets=[(120, 140, 1), (135, 145, 2)])
    with pytest.raises(ValueError, match="gap"):
        _groups(table, max_gap=float("nan"))


def test_solvent_selection_water_opt_in_and_possible_overlap():
    table = _table([7.26, 1.56], [.5, 1])
    assert not any(g["exclude"] for g in _groups(table, water=True))
    assert [g["exclude"] for g in _groups(table, solvent="CDCl3")] == [True, False]
    groups = _groups(table, solvent="CDCl3", water=True, brackets=[(100, 105, 1.7)])
    assert "overlap" in groups[0]["flags"] and not groups[0]["exclude"]
    assert groups[1]["exclude"] and "water" in groups[1]["flags"]
    # Even when the center falls outside the window, one line may overlap.
    for other in (7.29, 7.43):
        group, = _groups(_table([other, 7.26], [.8, .75]), solvent="CDCl3")
        assert "CDCl3" in group["flags"] and "overlap" in group["flags"]
        assert not group["exclude"]


def test_local_scan_against_printed_labels_and_manual_integral_windows():
    path = Path(__file__).resolve().parents[1] / "test problems + data/Spectra/nmr.jpg"
    if not path.exists():
        pytest.skip("Private development scan unavailable")
    table, _, _ = _digitize(_page(path.read_bytes()), box=(94, 1480, 3183, 2115),
                            x_left=11, x_right=-1)
    windows = [(565, 642, .96), (994, 1110, 1.97), (1168, 1284, 1.77), (2392, 2470, 2.30)]
    for brackets in ((), windows):
        groups = _groups(table, solvent="DMSO-d6", water=True, brackets=brackets)
        assert [x for g in groups for x in g["lines"]] == table.position.tolist()
        assert [g["position"] for g in groups] == pytest.approx(
            [9.547, 9.02, 7.28, 6.605, 3.23, 2.45, 1.92], abs=.015)
        assert [g["splitting"] for g in groups] == ["?", "?", "d", "d", "?", "?", "?"]
        assert [g["area"] for g in groups] == (
            [None, .96, 1.97, 1.77, None, None, 2.30] if brackets else [None] * 7)
        assert "uncertain" in groups[0]["flags"]
        assert [i for i, g in enumerate(groups) if g["exclude"]] == [4, 5]
        assert "water" in groups[4]["flags"] and "clipping" in groups[4]["flags"]
        assert "DMSO-d6" in groups[5]["flags"]
