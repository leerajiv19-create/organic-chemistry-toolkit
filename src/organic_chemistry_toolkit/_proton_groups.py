"""Tentative 1H signal groups from calibrated raster tips, not assignments."""

from math import isfinite
from statistics import fmean


# Approximate residual proton and water/HOD positions (ppm). HOD is the
# residual proton signal in D2O. Water elsewhere requires explicit opt-in.
_REFERENCES = {
    "CDCl3": (7.26, 1.56),
    "DMSO-d6": (2.50, 3.33),
    "CD3OD": (3.31, 4.87),
    "acetone-d6": (2.05, 2.84),
    "C6D6": (7.16, 0.40),
    "CD3CN": (1.94, 2.13),
    "D2O": (4.79, None),
}
_SOLVENTS = tuple(_REFERENCES)


def _clusters(rows, max_gap):
    """Separate close patterns if a gap dwarfs a local line spacing."""
    gaps = [a[0] - b[0] for a, b in zip(rows, rows[1:])]
    start = 0
    for i, gap in enumerate(gaps):
        adjacent = gaps[max(0, i - 1):i] + gaps[i + 1:i + 2]
        if gap > max_gap or any(gap > 3 * step for step in adjacent):
            yield rows[start:i + 1]
            start = i + 1
    if rows:
        yield rows[start:]


def _pattern(lines, heights, max_gap):
    """Require approximate first-order spacings and relative tip heights."""
    gaps = [a - b for a, b in zip(lines, lines[1:])]
    if not gaps or max(gaps) > max_gap or min(gaps) <= 0:
        return "?"
    if len(lines) == 2:
        return "d" if min(heights) >= .60 * max(heights) else "?"
    if max(gaps) > 1.3 * min(gaps):
        return "?"
    for label, ratios in (("t", (1, 2, 1)), ("q", (1, 3, 3, 1))):
        if len(lines) == len(ratios):
            scaled = [h / n for h, n in zip(heights, ratios)]
            if min(scaled) >= .70 * max(scaled):
                return label
    return "?"


def _groups(table, *, solvent="", water=False, brackets=(), max_gap=.18):
    """Return downfield-first suggestions; retain every tip even if excluded.

    Brackets are inclusive full-image x intervals with printed relative areas.
    A bracket can contain several signals: never apportion its area by height.
    """
    if not isfinite(max_gap) or max_gap <= 0:
        raise ValueError("Use a positive finite line gap in ppm.")
    windows = sorted(tuple(map(float, bracket)) for bracket in brackets)
    for i, (left, right, area) in enumerate(windows):
        if not all(map(isfinite, (left, right, area))) or left > right or area < 0:
            raise ValueError("Check integral pixel limits and relative area.")
        if i and left <= windows[i - 1][1]:
            raise ValueError("Use non-overlapping integral brackets.")

    name = next((s for s in _SOLVENTS if s.lower() == solvent.strip().lower()), "")
    residual, moisture = _REFERENCES.get(name, (None, None))
    references = []
    if name:
        references.append((name + (" water/HOD" if name == "D2O" else " solvent"), residual, .09))
        if water and moisture is not None:
            references.append(("water", moisture, .15))

    # Partition at both edges of each bracket before clustering uncovered tips.
    bins = [[] for _ in range(2 * len(windows) + 1)]
    index = 0
    for row in table.sort_values("pixel").itertuples(index=False):
        while index < len(windows) and row.pixel > windows[index][1]:
            index += 1
        inside = index < len(windows) and row.pixel >= windows[index][0]
        bins[2 * index + int(inside)].append((float(row.position), float(row.height)))

    results = []
    for i, rows in enumerate(bins):
        if not rows:
            continue
        rows.sort(reverse=True)
        area = windows[i // 2][2] if i % 2 else None
        for cluster in ([rows] if area is not None else _clusters(rows, max_gap)):
            lines, heights = zip(*cluster)
            flags = []
            splitting = _pattern(lines, heights, max_gap)
            if area is None and windows:
                flags.append("outside integral brackets")
            matches = [(label, ppm, tol) for label, ppm, tol in references
                       if lines[-1] <= ppm + tol and lines[0] >= ppm - tol]
            if heights.count(1.) > 1:
                flags.append("multiple maximum-height tips; check clipping")
                if matches:
                    splitting = "?"
            exclude = False
            for label, ppm, tolerance in matches:
                flags.append(f"possible {label} near {ppm:.2f} ppm")
                compact = (lines[0] - lines[-1] <= .10
                           and all(abs(x - ppm) <= tolerance for x in lines))
                # Deuterium-coupled residuals can have several tips. Avoid
                # hiding resolved sample patterns or broad mixed clusters.
                plausible = (len(lines) == 1 or (label == "water" and heights.count(1.) > 1)
                             or (name == "DMSO-d6" and label != "water"
                                 and len(lines) in (3, 5)))
                if len(matches) == 1 and area is None and compact and plausible and splitting == "?":
                    exclude = True
                else:
                    flags.append("possible sample overlap; retained")
                if len(lines) > 1:
                    flags.append("check overlapping lines")
            if len(lines) == 1:
                flags.append("single tip; splitting uncertain")
            elif splitting == "?":
                flags.append("unresolved pattern")
            elif splitting == "d":
                flags.append("possible doublet or separate signals")
            results.append(dict(position=fmean(lines), splitting=splitting, area=area,
                                flags="; ".join(flags), lines=lines, exclude=exclude))
    return sorted(results, key=lambda group: -group["position"])
