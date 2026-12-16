"""Offline peak-list import and schematic spectra for the dashboard."""

import csv
import math
from numbers import Integral


_MAX_PEAKS = 10_000
_COMPOUND = {"dd", "dt", "td", "dq", "qd", "tt"}
_UNRESOLVED = {"m", "exchange", "br", "?"}
_EXCHANGE_COLOR = "#8b3983"
_SPLITS = ("s", "d", "t", "q", "quint", "sext", "sept", "oct")
_ALIASES = dict(zip(
    ("singlet", "doublet", "triplet", "quartet", "quintet", "sextet", "septet", "octet"),
    _SPLITS,
))
_ALIASES.update({"multiplet": "m", "br s": "br", "broad": "br"})


def _number(value):
    if isinstance(value, bool):
        raise ValueError("Expected a number.")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("Expected a number.") from None
    if not math.isfinite(number) or abs(number) > 1e12:
        raise ValueError("Expected a finite number of magnitude at most 1e12.")
    return number


def _pair(position, intensity):
    x, y = _number(position), _number(intensity)
    if y <= 0:
        raise ValueError("Intensity or integral must be positive.")
    return x, y


def _read_peak_csv(text, *, ir=False, measured=False, proton=False):
    """Read CSV or TSV with optional IR widths or proton splitting labels."""
    if not isinstance(text, str) or len(text) > 500_000:
        raise ValueError("Paste at most 500,000 characters of peak data.")
    peaks = []
    delimiter = None
    for line, raw in enumerate(text.removeprefix("\ufeff").splitlines(), 1):
        if not raw.strip():
            continue
        if len(raw) > 512:
            raise ValueError(f"Line {line} exceeds 512 characters.")
        first = delimiter is None
        if first:
            delimiter = "\t" if "\t" in raw else ","
        try:
            row = next(csv.reader([raw], delimiter=delimiter, strict=True, skipinitialspace=True))
            if len(row) != 2 and not ((proton or ir and not measured) and len(row) == 3):
                raise ValueError("Expected two columns.")
            if first and ir and "ppm" in row[0].lower():
                raise ValueError("IR requires wavenumbers in cm⁻¹, not NMR chemical shifts in ppm.")
            if first and all(field.strip().lstrip("%").strip()[:1].isalpha() for field in row):
                if not any(field.strip().lower() in {"nan", "inf", "infinity"} for field in row):
                    if ir and not measured and ("transmittance" in row[1].lower() or "%t" in row[1].lower()):
                        raise ValueError("Choose Measured trace (%T) for transmittance data.")
                    continue
            if proton and len(row) == 3:
                from .structure_search import _proton

                # Also accept the assignment editor's ppm, splitting, H order.
                if row[1].strip().isalpha() or row[1].strip() == "?":
                    row[1], row[2] = row[2], row[1]
                x, label, area = _proton((_number(row[0]), row[2], _number(row[1])))
                peaks.append((x, area, label))
            elif measured:
                peaks.append(tuple(map(_number, row)))
            else:
                peak = _pair(*row[:2])
                if len(row) == 3:
                    width = _number(row[2])
                    if not 0 < width <= 1500:
                        raise ValueError("Use positive IR widths up to 1500 cm⁻¹.")
                    peak += (width,)
                peaks.append(peak)
        except (csv.Error, ValueError) as error:
            raise ValueError(f"Line {line}: {error}") from error
        if len(peaks) > _MAX_PEAKS:
            raise ValueError(f"Paste at most {_MAX_PEAKS} peaks.")
    if not peaks:
        raise ValueError("Paste at least one numeric peak.")
    if ir:
        from ._ir_plot import _check_ir
        _check_ir(p[0] for p in peaks)
    return peaks


def _multiplet(x, area, label, frequency, couplings=(7, 2)):
    """Binomial line weights sum to the specified integral."""
    if not isinstance(label, str) or len(label) > 32:
        raise ValueError("Expected a splitting label.")
    label = label.strip().lower()
    label = _ALIASES.get(label, label)
    if label in _SPLITS:
        groups = (label,)
    elif label in _COMPOUND:
        groups = tuple(label)
    elif label in _UNRESOLVED:
        groups = ()
    else:
        raise ValueError("Unsupported splitting label.")
    lines = [(x, area)]
    for group, coupling in zip(groups, couplings):
        n = _SPLITS.index(group)
        lines = [
            (center + (i - n / 2) * coupling / frequency, weight * (math.comb(n, i) / 2**n))
            for center, weight in lines for i in range(n + 1)
        ]
    return label, lines


def _expanded_signals(fig, grid, groups, frequency, selected, linewidth, sites):
    """Show isolated first-order patterns with independent vertical scales."""
    import numpy as np

    names = {v: k for k, v in _ALIASES.items() if v in _SPLITS}
    for column, (index, center, label, lines) in enumerate(groups):
        ax = fig.add_subplot(grid[1, column])
        color = "#c2410c" if index == selected else _EXCHANGE_COLOR if label == "exchange" else "#155e75"
        # A single illustrative broadened envelope, not a fitted exchange rate.
        width = max(5, linewidth) if label == "exchange" else linewidth
        offsets = [(x - center) * frequency for x, _ in lines]
        span = max(7, max(map(abs, offsets)) + max(4, 3 * width))
        hz = np.linspace(-span, span, 1601)
        trace = sum(weight / (1 + ((hz - offset) / (width / 2)) ** 2)
                    for offset, (_, weight) in zip(offsets, lines))
        ax.plot(hz, trace / trace.max(), color=color, lw=1.5)
        ax.set(xlim=(span, -span), ylim=(0, 1.1), yticks=[], xlabel="Offset (Hz)")
        ax.spines[["top", "right", "left"]].set_visible(False)
        name = names.get(label, label)
        if label == "exchange":
            name = f"{sites.get(index, 'exchange')} · unsplit"
        if len(lines) > 1 and label in _SPLITS:
            name += "  ·  " + ":".join(str(math.comb(len(lines) - 1, j)) for j in range(len(lines)))
        ax.set_title(f"{center:g} ppm · {name}", color=color, fontsize=9)


def _integral(ax, sticks):
    """Accumulate line areas downfield to upfield, including off-screen lines."""
    import numpy as np

    xs, weights, _ = zip(*sorted(sticks, reverse=True))
    total = np.cumsum(weights)
    scale = ax.twinx()
    color = "#6d28d9"
    left, right = ax.get_xlim()
    scale.step([max(left, xs[0]), *xs, min(right, xs[-1])], [0, *total, total[-1]],
               where="post", color=color, lw=1.4)
    scale.set_ylim(0, total[-1] * 1.1)
    scale.set_ylabel("Cumulative H", color=color)
    scale.tick_params(axis="y", colors=color)


def _plot_spectrum(kind, peaks, *, selected=None, frequency=400, measured=False, exchange_sites=None, resolved_j=None,
                   couplings=(7, 2), linewidth=0.7, integrate=False, expand=True, window=None, zoom=1):
    """Return a Figure of relative sticks; selected indexes the original rows.

    Proton triples give ppm, integral and splitting; frequency is in MHz,
    illustrative couplings and expanded Lorentzian FWHM in Hz.
    IR accepts relative absorbance peaks with optional FWHM or measured %T.
    """
    from matplotlib.figure import Figure

    titles = {"1H": "¹H NMR", "13C": "¹³C NMR", "IR": "IR", "MS": "Mass spectrum"}
    if kind not in titles:
        raise ValueError("Choose 1H, 13C, IR or MS.")
    frequency = _number(frequency)
    if not 1 <= frequency <= 10_000:
        raise ValueError("Frequency must be between 1 and 10,000 MHz.")
    linewidth = _number(linewidth)
    couplings = tuple(map(_number, couplings))
    if not 0.1 <= linewidth <= 30 or len(couplings) != 2 or not all(0 < j <= 100 for j in couplings):
        raise ValueError("Use two positive J values up to 100 Hz and linewidth 0.1–30 Hz.")
    if kind == "IR":
        from ._ir_plot import _draw_ir
        bands = []
        for row in peaks:
            if len(row) not in ((2,) if measured else (2, 3)):
                raise ValueError("Use IR position and intensity, with optional peak width.")
            band = tuple(map(_number, row))
            if not measured and (band[1] <= 0 or (len(band) == 3 and not 0 < band[2] <= 1500)):
                raise ValueError("Use positive IR intensities and widths up to 1500 cm⁻¹.")
            bands.append(band)
        if not 1 <= len(bands) <= 10_000:
            raise ValueError("Enter 1 to 10,000 IR rows.")
        if selected is not None and (type(selected) != int or not 0 <= selected < len(bands)):
            raise ValueError("Selected peak index is out of range.")
        fig = Figure(figsize=(11, 4.6), layout="constrained")
        _draw_ir(fig.subplots(), bands, selected=selected, measured=measured,
                 title="IR · supplied transmittance" if measured else "IR · simulated from peak list")
        return fig
    signals = []
    sticks = []
    resolved = []
    split_labels = set()
    exchange = set()
    sites = exchange_sites or {}
    for index, row in enumerate(peaks):
        if index >= _MAX_PEAKS:
            raise ValueError(f"Plot at most {_MAX_PEAKS} peaks.")
        if (isinstance(row, (str, bytes)) or not hasattr(row, "__len__")
                or len(row) not in ((2, 3) if kind == "1H" else (2,))):
            raise ValueError(f"Invalid peak format at index {index}.")
        x, y = _pair(row[0], row[1])
        if kind == "MS" and x <= 0:
            raise ValueError("m/z must be positive.")
        caption = f"{x:g}"
        lines = [(x, y)]
        if len(row) == 3:
            if resolved_j and index in resolved_j:
                from .visualization import _multiplet_lines

                label = row[2]
                pattern = [(n, j) for j, n in resolved_j[index]]
                lines = [(x + hz / frequency, y * weight) for hz, weight in _multiplet_lines(pattern)]
            else:
                label, lines = _multiplet(x, y, row[2], frequency, couplings)
            split_labels.add(label)
            if label == "exchange":
                exchange.add(index)
            caption += f"\n{y:g}H, {sites.get(index, label) if label == 'exchange' else label}"
            if label not in _UNRESOLVED or label == "exchange":
                resolved.append((index, x, label, lines))
        signals.append((x, max(height for _, height in lines), caption))
        sticks.extend((position, height, index) for position, height in lines)
    if not signals:
        raise ValueError("Provide at least one peak.")
    if selected is not None and (
        isinstance(selected, bool) or not isinstance(selected, Integral) or not 0 <= selected < len(signals)
    ):
        raise ValueError("Selected peak index is out of range.")

    expand = expand and bool(resolved)
    fig = Figure(figsize=(10, 5.9 if expand else 3.6), layout="constrained")
    if expand:
        groups = sorted(resolved, key=lambda g: (g[0] != selected, len(g[3]) == 1, -g[1]))[:4]
        groups.sort(key=lambda g: -g[1])
        grid = fig.add_gridspec(2, len(groups), height_ratios=(2, 1), hspace=0.13)
        ax = fig.add_subplot(grid[0, :])
        _expanded_signals(fig, grid, groups, frequency, selected, linewidth, sites)
    else:
        ax = fig.subplots()
    title = titles[kind]
    if resolved_j:
        title += f"  ·  {frequency:g} MHz  ·  supplied J where listed; other spacings illustrative"
    elif split_labels - _UNRESOLVED - {"s"}:
        title += f"  ·  {frequency:g} MHz  ·  illustrative J = {couplings[0]:g} Hz"
        if split_labels & _COMPOUND:
            title += f" and {couplings[1]:g} Hz"
    if split_labels & (_UNRESOLVED - {"exchange"}):
        title += "  ·  unresolved: centers only"
    if exchange:
        title += "  ·  fast exchange: no resolved splitting"
    ax.set_title(title, loc="left", fontsize=11)
    ax.set_xlabel("m/z" if kind == "MS" else "Chemical shift δ (ppm)")
    ax.set_ylabel("Relative intensity (%)")
    ax.set_ylim(-3, 128)
    ax.set_yticks(range(0, 101, 25))
    ax.spines[["top", "right"]].set_visible(False)
    ax.axhline(0, color="#64748b", lw=0.8)
    maximum = max(height for _, height, _ in sticks)
    for highlight, color in ((False, "#155e75"), (True, "#c2410c")):
        group = [(x, y / maximum * 100, _EXCHANGE_COLOR if i in exchange and not highlight else color)
                 for x, y, i in sticks if (i == selected) == highlight]
        if group:
            xs, ys, colors = zip(*group)
            ax.vlines(xs, 0, ys, color=colors, lw=1.6 if highlight else 0.85)

    low = min(x for x, _, _ in sticks)
    high = max(x for x, _, _ in sticks)
    if kind == "MS":
        low = 0
    padding = max(high - low, 1) * 0.08
    ax.set_xlim((0, high + padding) if kind == "MS" else (high + padding, low - padding))
    if window is not None:
        ax.set_xlim(window)
    if zoom > 1 and selected is not None:
        center = signals[selected][0]
        left, right = ax.get_xlim()
        half = (left - right) / (2 * zoom)
        ax.set_xlim(center + half, center - half)
    if integrate and kind == "1H":
        _integral(ax, sticks)

    # Give the selected signal first claim on label space in crowded lists.
    marked = []
    start, stop = sorted(ax.get_xlim())
    clearance = (stop - start) * 0.11
    for i in sorted(range(len(signals)), key=lambda i: (i != selected, i in exchange, -signals[i][1])):
        x, y, caption = signals[i]
        if not start <= x <= stop:
            continue
        position = x
        if any(abs(x - other) < clearance for other, _ in marked):
            # Keep a nearby carbon multiplet and exchangeable proton distinct.
            if i not in exchange and not any(j in exchange and abs(x-other) < clearance for other, j in marked):
                continue
            position = next((p for p in (x - 1.5 * clearance, x + 1.5 * clearance)
                             if start < p < stop and all(abs(p-other) >= clearance for other, _ in marked)), None)
            if position is None:
                continue
        marked.append((position, i))
        color = "#c2410c" if i == selected else _EXCHANGE_COLOR if i in exchange else "#164e63"
        height = y / maximum * 100
        ax.annotate(caption, (x, height), xytext=(position, height + (9 if position != x else 3)),
                    arrowprops=dict(arrowstyle="-", color=color) if position != x else None,
                    ha="center", va="bottom", fontsize=9, color=color,
                    weight="bold" if i == selected else "normal",
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 1})
    return fig


def _plot_links(mode, links, h, c, selected):
    """Plot only the entered cross-peaks, in observed rather than fitted ppm."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=(6, 3.8), layout="constrained")
    ax = fig.subplots()
    for kind, i, j in links:
        if mode != kind:
            continue
        x = h[i - 1][0]
        y = h[j - 1][0] if mode == "COSY" else c[j - 1]
        active = (min(i, j), max(i, j)) == selected if mode == "COSY" else (i, j) == selected
        points = [(x, y), (y, x)] if mode == "COSY" else [(x, y)]
        for a, b in points:
            ax.scatter(a, b, marker="x", s=85 if active else 35, color="#c2410c" if active else "#155e75")
    ax.set(xlabel="¹H / ppm", ylabel=("¹H" if mode == "COSY" else "¹³C") + " / ppm",
           title=mode + " · entered cross-peaks")
    ax.invert_xaxis()
    ax.invert_yaxis()
    ax.grid(alpha=0.18)
    return fig
