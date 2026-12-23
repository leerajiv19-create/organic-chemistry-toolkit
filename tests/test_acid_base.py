import pytest

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _plots


def test_sulfuric_acid_crossovers_and_plot(monkeypatch):
    figures = []
    monkeypatch.setattr("organic_chemistry_toolkit.analysis._show", figures.append)
    with _plots._inline_plots():
        first = octk.acid_base("H2SO4", pH=-3)
        second = octk.acid_base("H₂SO₄", pH=1.99)
    assert first["H2SO4"] == pytest.approx(first["HSO4-"])
    assert second["HSO4-"] == pytest.approx(second["SO4^2-"])
    assert second["H2SO4"] > 0
    curves = figures[0].axes[0].lines[:3]
    assert curves[0].get_xdata().min() < -3
    assert sum(line.get_ydata() for line in curves) == pytest.approx(100)


@pytest.mark.parametrize("constants,ph,weights", [
    (4.76, 4.76, [1, 1]),
    ([3, 5], 4, [1, 10, 1]),
    ((2, 7, 12), 7, [1, 100000, 100000, 1]),
    ([2, 7, 12], 1000, [0, 0, 0, 1]),
])
def test_all_forms_share_one_total(constants, ph, weights):
    with _plots._inline_plots():
        values = octk.acid_base(constants, pH=ph)
    assert list(values.values()) == pytest.approx([100 * n / sum(weights) for n in weights])


@pytest.mark.parametrize("bad", [[], [4, 2], [1, float("nan")], [[1, 2]], "unknown", None])
def test_invalid_acid_constants(bad):
    with pytest.raises(ValueError, match="pKa"):
        octk.acid_base(bad)
