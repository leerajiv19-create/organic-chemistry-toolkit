"""First-order 1H stick controls; ppm and raster sampling are independent of field."""

import pandas as pd
import pytest

from organic_chemistry_toolkit._proton_groups import _groups
from organic_chemistry_toolkit.structure_search import _proton


def _tips(offsets, heights, scale=4, start=4):
    # Hz offsets at 400 MHz, sampled at `scale` pixels per Hz.
    return pd.DataFrame(dict(pixel=[100 + scale * x for x in offsets],
                             position=[start - x / 400 for x in offsets],
                             height=heights))


@pytest.mark.parametrize("label,ratios", [
    ("d", [1, 1]), ("t", [1, 2, 1]), ("q", [1, 3, 3, 1]),
    ("quint", [1, 4, 6, 4, 1]), ("sext", [1, 5, 10, 10, 5, 1]),
    ("sept", [1, 6, 15, 20, 15, 6, 1]), ("oct", [1, 7, 21, 35, 35, 21, 7, 1]),
])
def test_equivalent_neighbours_and_parser(label, ratios):
    table = _tips([7 * i for i in range(len(ratios))], [h / max(ratios) for h in ratios])
    group, = _groups(table, frequency=400)
    assert group["couplings"] == pytest.approx((7.,))
    assert _proton((group["position"], group["splitting"], 1))[1] == label


@pytest.mark.parametrize("large,small", [(8, 2), (9, 6), (9, 3)])
def test_dd_two_inequivalent_neighbours(large, small):
    offsets = sorted(a + b for a in (0, large) for b in (0, small))
    table = _tips(offsets, [.74, .75, .72, .74])
    table.pixel = 500 - table.pixel
    unknown, = _groups(table)
    assert unknown["splitting"] == "dd" and unknown["couplings"] == ()
    group, = _groups(table, frequency=400, brackets=[(100, 400, 1.05)])
    assert group["couplings"] == pytest.approx((large, small))
    assert group["area"] == 1.05 and "two doublets" in group["flags"]
    assert _proton((group["position"], group["splitting"], 1))[1] == "dd"


def test_dd_unequal_raster_rounding_and_frequency_scaling():
    table = _tips([0, 3, 9, 12.25], [.7] * 4)
    for frequency in (200, 400):
        group, = _groups(table, frequency=frequency)
        assert group["couplings"] == pytest.approx(
            (9.125 * frequency / 400, 3.125 * frequency / 400))


def test_widely_separated_pairs_require_explicit_grouping():
    table = _tips([0, 2, 12, 14], [.8] * 4)
    assert [g["splitting"] for g in _groups(table)] == ["d", "d"]
    group, = _groups(table, frequency=400, brackets=[(100, 156, 1)])
    assert group["couplings"] == pytest.approx((12, 2))
    assert "two doublets" in group["flags"]


@pytest.mark.parametrize("offsets,heights", [
    ([0, 3, 6, 9], [.7] * 4),  # degenerate 2:1 spacing
    ([0, 3, 9, 14], [.7] * 4),  # mismatched outer gaps
    ([0, 3, 9, 12], [.2, .6, .6, .2]),  # quartet heights but dd gaps
    ([0, 3, 9, 12], [1.] * 4),  # possible clipping
    ([0, 3, 9, 12], [0.] * 4),
    ([0, 3, 3, 6], [.7] * 4),
])
def test_ambiguous_four_tip_bracket(offsets, heights):
    group, = _groups(_tips(offsets, heights), frequency=400, brackets=[(90, 200, 2)])
    assert group["splitting"] == "?" and not group["couplings"]
    assert len(group["lines"]) == 4 and group["area"] == 2


@pytest.mark.parametrize("offsets", [[0, 3], [0, 4, 10, 14]])
def test_too_few_pixels_to_support_splitting(offsets):
    group, = _groups(_tips(offsets, [.8] * len(offsets), scale=1), frequency=400)
    assert "resolution" in group["flags"] and not group["couplings"]
    assert group["splitting"] == "?"


def test_no_j_for_reference_overlap_or_implausible_separation():
    for offsets in ([0, 7], [0, 3, 9, 12]):
        group, = _groups(_tips(offsets, [.8] * len(offsets), start=7.26),
                         frequency=400, solvent="CDCl3")
        assert not group["exclude"] and "overlap" in group["flags"]
        assert not group["couplings"]
    group, = _groups(_tips([0, 60], [.7, .8]), frequency=400)
    assert "large apparent spacing" in group["flags"] and not group["couplings"]


def test_limited_resolution_does_not_cause_solvent_exclusion():
    table = _tips([0, 3, 6], [.4, .8, .4], scale=1, start=2.51)
    group, = _groups(table, frequency=400, solvent="DMSO-d6")
    assert not group["exclude"] and "resolution" in group["flags"]
    assert not group["couplings"]


@pytest.mark.parametrize("frequency", [True, -1, float("nan"), float("inf")])
def test_invalid_frequency(frequency):
    with pytest.raises(ValueError, match="frequency"):
        _groups(_tips([0, 7], [.8, .8]), frequency=frequency)
