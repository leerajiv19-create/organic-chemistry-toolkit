"""Peak import and offline rendering checks."""

import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from organic_chemistry_toolkit._spectrum_plot import _plot_spectrum, _read_peak_csv


@pytest.mark.parametrize("text", [
    '\ufeff"ppm","intensity"\r\n"4.1",1e2\r\n\r\n-0.1,10\n4.1,2',
    "4.1\t100\n-.1\t10\n4.1\t2",
    "Chemical shift\tRelative intensity (%)\n4.1\t100\n-.1\t10\n4.1\t2",
])
def test_import_preserves_order_and_duplicate_positions(text):
    assert _read_peak_csv(text) == [(4.1, 100), (-0.1, 10), (4.1, 2)]


@pytest.mark.parametrize("text", [
    None, "", "ppm,intensity", "data.csv", "1,2,3", "1,2\n3\t4", "1,0", "1,-1",
    "NaN,2", "2,inf", "1,1e400", "1,2\n1,2+3", '"1,2', "1,2\n" * 10_001, " " * 500_001,
])
def test_invalid_paste(text):
    with pytest.raises(ValueError):
        _read_peak_csv(text)


@pytest.mark.parametrize("kind", ["1H", "13C", "MS"])
def test_render_axes_and_highlight_in_original_order(kind):
    fig = _plot_spectrum(kind, [(1715, 5), (3300, 10)], selected=0)
    assert isinstance(fig, Figure)
    FigureCanvasAgg(fig).draw()
    ax = fig.axes[0]
    assert ax.xaxis_inverted() == (kind != "MS")
    normal, selected = ax.collections
    assert tuple(normal.get_colors()[0]) != tuple(selected.get_colors()[0])
    base, tip = selected.get_segments()[0]
    assert tuple(tip) == (1715, 50)
    assert ax.transData.transform(tip)[1] > ax.transData.transform(base)[1]
    assert any(label.get_text() == "1715" for label in ax.texts)


def test_ir_transmittance_and_widths():
    data = _read_peak_csv("cm-1,intensity,FWHM\n1715,80,20\n3360,100,320", ir=True)
    fig = _plot_spectrum("IR", data, selected=0)
    FigureCanvasAgg(fig).draw()
    ax = fig.axes[0]
    assert ax.get_xlim() == (4000, 400) and not ax.yaxis_inverted()
    x, y = ax.lines[0].get_data()
    assert y.min() > 0 and y.max() <= 100
    assert y[x == 1715] < y[x == 1815]
    assert y[x == 3460] < y[x == 1815]
    assert tuple(ax.collections[0].get_offsets()[0]) == (1715, y[x == 1715][0])


def test_ir_measured_trace_preserves_values_and_row_selection():
    data = _read_peak_csv("cm-1,%T\n4000,98\n1700,0\n600,85", ir=True, measured=True)
    ax = _plot_spectrum("IR", data, measured=True, selected=0).axes[0]
    assert ax.lines[0].get_xydata().tolist() == [[600, 85], [1700, 0], [4000, 98]]
    assert tuple(ax.collections[0].get_offsets()[0]) == (4000, 98)
    with pytest.raises(ValueError):
        _plot_spectrum("IR", [(400, 10), (500, 105)], measured=True)


@pytest.mark.parametrize("text", ["ppm,integral\n1.25,3\n2.05,3\n4.12,2", "1.25,3", "cm-1,%T\n1700,30",
                                  "1700,50,-1", "4400,10"])
def test_wrong_ir_input_cannot_be_plotted_or_transferred(text):
    with pytest.raises(ValueError):
        _read_peak_csv(text, ir=True)


def test_ir_group_markers_and_local_conjugation():
    from rdkit import Chem
    from organic_chemistry_toolkit._ir_plot import _ir_bands

    def bands(smiles):
        return {center: width for center, _, width, _ in _ir_bands(Chem.MolFromSmiles(smiles))}

    assert bands("CCO")[3370] > 10 * bands("C#CCC")[3305]
    assert 3370 not in bands("CCOCC")
    assert {910, 990, 1645} <= bands("C=CCCCCCC").keys()
    assert {2720, 2820, 1730} <= bands("CCCC=O").keys()
    assert {1685, 1715} <= bands("C=CC(=O)CCC(C)=O").keys()
    assert 1720 in bands("CCOC(=O)c1ccccc1")
    assert bands("CCCCCC(=O)O")[2930] > bands("CCO")[3370]


@pytest.mark.parametrize("frequency", [200, 400, 800])
def test_first_order_spacing_and_integrated_ratio(frequency):
    fig = _plot_spectrum("1H", [(1.2, 3, "triplet"), (4.1, 2, "q")], selected=1, frequency=frequency)
    FigureCanvasAgg(fig).draw()
    triplet, quartet = [c.get_segments() for c in fig.axes[0].collections]
    assert [line[1, 0] for line in triplet] == pytest.approx([1.2 - 7/frequency, 1.2, 1.2 + 7/frequency])
    assert [line[1, 1] for line in triplet] == pytest.approx([50, 100, 50])
    assert [line[1, 1] for line in quartet] == pytest.approx([100/6, 50, 50, 100/6])
    assert any("2H, q" in label.get_text() for label in fig.axes[0].texts)


@pytest.mark.parametrize("smiles,site,count", [("CCO", "OH", 1), ("CCN", "NH", 2)])
def test_fast_exchange_is_separate_from_ethyl_quartet(smiles, site, count):
    from organic_chemistry_toolkit import predict_h_nmr

    rows = list(predict_h_nmr(smiles).itertuples())
    sites = {i: r.environment for i, r in enumerate(rows) if r.splitting == "exchange"}
    fig = _plot_spectrum("1H", [(r.ppm, r.H, r.splitting) for r in rows], exchange_sites=sites)
    FigureCanvasAgg(fig).draw()
    labels = {t.get_text().splitlines()[-1]: t.get_window_extent() for t in fig.axes[0].texts}
    assert not labels[f"{count}H, {site}"].overlaps(labels["2H, q"])
    assert "3H, t" in labels
    exchange = next(ax for ax in fig.axes if f"{site} · unsplit" in ax.get_title())
    y = exchange.lines[0].get_ydata()
    assert sum((y[1:-1] > y[:-2]) & (y[1:-1] > y[2:])) == 1


def test_supplied_couplings_replace_illustrative_spacings_per_signal():
    fig = _plot_spectrum("1H", [(4, 2, "qd"), (1, 3, "t")],
                         resolved_j={0: ((7, 3), (5, 1)), 1: ((7, 2),)})
    lines = fig.axes[0].collections[0].get_segments()
    assert sorted(round((line[0, 0] - 4) * 400) for line in lines[:8]) == [-13, -8, -6, -1, 1, 6, 8, 13]
    assert len(lines) == 11


def test_compound_and_unresolved_splitting():
    ax = _plot_spectrum("1H", [(3, 1, "dq"), (6, 1, "m"), (8, 1, "exchange")], selected=0).axes[0]
    unresolved, resolved = ax.collections
    assert len(unresolved.get_segments()) == 2
    assert len(resolved.get_segments()) == 8
    assert "centers only" in ax.get_title(loc="left")


def test_proton_paste_expands_known_patterns_only():
    rows = _read_peak_csv("ppm,H,split\n1.25,3,triplet\n2,3\n4.12,q,2\n7,5,m", proton=True)
    fig = _plot_spectrum("1H", rows, selected=0, frequency=500)
    overview, quartet, triplet = fig.axes
    assert "1:3:3:1" in quartet.get_title() and "1:2:1" in triplet.get_title()
    assert overview.collections[-1].get_segments()[0][0, 0] == pytest.approx(1.25 - 7 / 500)
    for ax, count in [(quartet, 4), (triplet, 3)]:
        y = ax.lines[0].get_ydata()
        assert sum((y[1:-1] > y[:-2]) & (y[1:-1] > y[2:])) == count
    with pytest.raises(ValueError, match="splitting"):
        _read_peak_csv("1.25,3,invalid", proton=True)


@pytest.mark.parametrize("selected", [None, 1])
def test_naphthalene_overlapping_estimates_keep_both_integrals(selected):
    from organic_chemistry_toolkit import predict_h_nmr

    rows = predict_h_nmr("c1ccc2ccccc2c1")
    peaks = [(r.ppm, r.H, r.splitting) for r in rows.itertuples()]
    fig = _plot_spectrum("1H", peaks, selected=selected, integrate=True)
    overview, integral = fig.axes
    label, = overview.texts
    assert "8H total" in label.get_text() and "4H (m) + 4H (m)" in label.get_text()
    assert integral.lines[0].get_ydata()[-1] == 8


def test_dense_samples_keep_selected_label_and_every_stick():
    samples = [(i / 100, 1) for i in range(1000)]
    ax = _plot_spectrum("1H", samples, selected=321).axes[0]
    assert sum(len(c.get_segments()) for c in ax.collections) == len(samples)
    assert len(ax.texts) < 12
    assert "3.21" in [label.get_text() for label in ax.texts]


def test_equal_couplings_add_at_shared_line():
    fig = _plot_spectrum("1H", [(3, 1, "dd")], couplings=(7, 7), integrate=True)
    segments = fig.axes[0].collections[0].get_segments()
    assert [s[1, 1] for s in segments] == pytest.approx([50, 100, 50])
    assert fig.axes[-1].lines[0].get_ydata()[-1] == pytest.approx(1)


def test_carbon_coincidences_are_counted_even_when_selected():
    fig = _plot_spectrum("13C", [(30, 1), (30, 1), (31, 1)], selected=1)
    assert {t.get_text() for t in fig.axes[0].texts} == {"30 ppm\n2 overlapping", "31"}


def test_polycyclic_imine_keeps_its_proton_and_crowded_groups():
    from organic_chemistry_toolkit import predict_h_nmr
    table = predict_h_nmr("C1=CCC2(C=NC3CCCC3)C=Cc3ccccc3C2C1")
    assert table.query("environment == 'imine'").H.sum() == 1
    fig = _plot_spectrum("1H", [(r.ppm, r.H, r.splitting) for r in table.itertuples()], integrate=True)
    assert len(fig.axes[0].texts) == table.ppm.nunique()
    assert fig.axes[-1].lines[0].get_ydata()[-1] == pytest.approx(table.H.sum())
    FigureCanvasAgg(fig).draw()
    top = fig.axes[-1].transData.transform((0, table.H.sum()))[1]
    assert all(t.get_bbox_patch().get_window_extent().ymin > top for t in fig.axes[0].texts)


@pytest.mark.parametrize("smiles", ["COc1ccccc1", "Cc1ccccc1", "CC(O)CO", "CCCCC", "CCCO"])
def test_crowded_estimates_label_every_center(smiles):
    from itertools import combinations
    from organic_chemistry_toolkit import predict_h_nmr

    table = predict_h_nmr(smiles)
    fig = _plot_spectrum("1H", [(r.ppm, r.H, r.splitting) for r in table.itertuples()])
    FigureCanvasAgg(fig).draw()
    boxes = [t.get_bbox_patch().get_window_extent() for t in fig.axes[0].texts]
    assert len(boxes) == table.ppm.nunique()
    assert not any(a.overlaps(b) for a, b in combinations(boxes, 2))


@pytest.mark.parametrize("kind, peaks, options", [
    ("UV", [(1, 2)], {}), ("MS", [], {}), ("MS", [(-5, 1)], {}),
    ("IR", [(1715, 0)], {}), ("13C", [(1, 2, "d")], {}), ("1H", [(1, 2, "bad")], {}),
    ("1H", [(1, 2)], {"frequency": 0}), ("1H", [(1, 2)], {"selected": -1}),
    ("1H", [(1, 2)], {"selected": 1}), ("1H", [(1, 2)], {"selected": True}),
])
def test_reject_invalid_plot(kind, peaks, options):
    with pytest.raises(ValueError):
        _plot_spectrum(kind, peaks, **options)
