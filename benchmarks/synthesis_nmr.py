"""Offline plot integrity audit. Run from a checkout with the dashboard installed.

Exercises actual forward products and archived synthesis targets, not measured
spectra. Count exact structures once; separate co-products, retain stereo.
"""

import csv
from collections import Counter
from itertools import combinations
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._aromatic_nmr import _ring_lines
from organic_chemistry_toolkit._spectrum_plot import _plot_spectrum, _unplaced_note
from organic_chemistry_toolkit.registry import _exercise_data


ROOT = Path(__file__).parent


def _products():
    for line in _exercise_data.strip().splitlines():
        _, start, _, sequence = line.split(" ", 3)
        inputs = {start}
        for step in sequence.split(";"):
            name, _, partner = step.lstrip("^").partition("|")
            outputs = set()
            for s in sorted(inputs):
                a, b = (partner, s) if step.startswith("^") else (s, partner or None)
                for group in kit.reaction_outcomes(a, name, b)["outcomes"]:
                    outputs.update(group)
            yield from sorted(outputs)
            inputs = outputs


def _targets():
    for filename in ("current.csv", "challenge-current.csv"):
        with (ROOT / "phase5" / filename).open(encoding="utf8", newline="") as f:
            for row in csv.DictReader(f):
                if int(row["exact_replays"]):
                    yield row["target"]
    with (ROOT / "chemistry_steps/results-1.6.0-preview.csv").open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f):
            if row["result"] in {"match", "found"}:
                yield from row["expected"].split(".")


def _structures(smiles):
    return {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles}


def _audit(s, proton, counts):
    mol = Chem.MolFromSmiles(s)
    kind = "1H" if proton else "13C"
    expected = sum(a.GetAtomicNum() == (1 if proton else 6) for a in Chem.AddHs(mol).GetAtoms())
    if not expected:
        return
    table = kit.predict_h_nmr(mol) if proton else kit.predict_c_nmr(mol)
    rows = list(table.dropna(subset=["ppm"]).itertuples())
    nucleus = "H" if proton else "C"
    if note := _unplaced_note(table, nucleus):
        print(s, kind, note, flush=True)
        counts[f"{kind} unplaced nuclei"] += int(table[table.ppm.isna()][nucleus].sum())
    if table[nucleus].sum() != expected:
        yield "missing nuclei"
    if not rows:
        return
    peaks = [(r.ppm, r.H, r.splitting) if proton else (r.ppm, 1) for r in rows]
    sites = {i: r.environment for i, r in enumerate(rows) if proton and r.splitting == "exchange"}
    lines = _ring_lines(mol, rows, 400) if proton else []
    counts[kind] += 1
    counts["ring traces"] += bool(lines)
    fig = _plot_spectrum(kind, peaks, aromatic_lines=lines, exchange_sites=sites, integrate=proton)
    FigureCanvasAgg(fig).draw()
    labels = [t.get_bbox_patch().get_window_extent() for t in fig.axes[0].texts]
    if len(labels) != table.ppm.nunique():
        yield "unlabelled centers"
    if any(a.overlaps(b) for a, b in combinations(labels, 2)):
        yield "overlapping labels"
    if proton and abs(fig.axes[-1].lines[0].get_ydata()[-1] - expected) > 1e-6:
        yield "integral mismatch"
    fig.clear()


if __name__ == "__main__":
    products, targets = _structures(_products()), _structures(_targets())
    print(len(products), "generated products;", len(targets), "archived targets;",
          len(products | targets), "unique structures", flush=True)
    counts, issues = Counter(), Counter()
    for s in sorted(products | targets):
        for proton in (True, False):
            for issue in _audit(s, proton, counts):
                print(s, "1H" if proton else "13C", issue, flush=True)
                issues[issue] += 1
    print(dict(counts), "issues:", dict(issues))
    raise SystemExit(bool(issues))
