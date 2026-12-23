"""Mirror plots and provisional, one-to-one position comparisons."""

import numpy as np
import pandas as pd
from rdkit import Chem

from .spectroscopy import predict_c_nmr, predict_h_nmr


def _match(predicted, observed, tolerance):
    """Maximize the number within tolerance, then minimize total distance."""
    from scipy.optimize import linear_sum_assignment

    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Tolerance must be positive.")
    if max(len(predicted), len(observed)) > 1000:
        raise ValueError("Compare up to 1,000 positions per list.")
    d = np.abs(np.subtract.outer(predicted, observed))
    if not np.isfinite(d).all():
        raise ValueError("Use finite positions.")
    cost = np.where(d <= tolerance, d / tolerance, min(d.shape) + 1)
    return {int(i): int(j) for i, j in zip(*linear_sum_assignment(cost)) if d[i, j] <= tolerance}


def _positions(mol, kind, model=None, *, solvent=None):
    if kind == "IR":
        from ._ir_plot import _ir_bands
        return pd.DataFrame([(x, label) for x, _, _, label in _ir_bands(mol)],
                            columns=["position", "environment"])
    if kind == "EI":
        from .analysis import _ei_fragments
        if len(Chem.GetMolFrags(mol)) != 1 or any(
                a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            raise ValueError("Use one neutral, unlabelled closed-shell molecule for EI.")
        mass = sum(Chem.GetPeriodicTable().GetMostCommonIsotope(a.GetAtomicNum())
                   + a.GetTotalNumHs() for a in mol.GetAtoms())
        ions = {mass: ["M⁺·"]}
        for mz, ion, *_ in _ei_fragments(mol).itertuples(index=False, name=None):
            ions.setdefault(mz, []).append(ion)
        return pd.DataFrame([(mz, " / ".join(names)) for mz, names in sorted(ions.items())],
                            columns=["position", "environment"])
    frame = (predict_h_nmr if kind == "1H" else predict_c_nmr)(mol)
    if kind == "1H" and solvent is not None and (solvent or model):
        from .spectroscopy import _condition_protons
        from ._shift_v2 import _solvent
        frame = _condition_protons(mol, frame, _solvent(solvent), model, split_pairs=True)
    elif solvent is not None:
        from ._shift_v2 import _refine_v2
        if not model:
            raise ValueError("Select a local V2 shift model JSON or switch back to Rules / V1.")
        frame = _refine_v2(mol, frame, model, solvent)
    elif model:
        from ._local_shifts import _model, _refine
        frame = _refine(mol, frame, _model(model))
    return frame.rename(columns={"ppm": "position", "ppm_range": "rule range"})


def _compare(frame, observed, kind, tolerance, highlight=None):
    from matplotlib.figure import Figure

    usable = frame.dropna(subset=["position"])
    predicted = usable.position.tolist()
    if not predicted:
        raise ValueError("No predicted positions for this structure and method.")
    # An exchangeable proton's broad midpoint is a poor competitor for
    # a carbon-bound shift (e.g. ethanol in D2O). Keep it visible but unpaired.
    eligible = [i for i, r in enumerate(usable.itertuples()) if getattr(r, "splitting", "") != "exchange"]
    matches = {eligible[i]: j for i, j in
               _match([predicted[i] for i in eligible], observed, tolerance).items()}
    report = frame.copy()
    report["observed"] = np.nan
    for i, j in matches.items():
        report.loc[usable.index[i], "observed"] = observed[j]
    report["Δ calc−obs"] = report.position - report.observed
    unmatched = [x for j, x in enumerate(observed) if j not in matches.values()]
    unit = {"IR": "cm⁻¹", "EI": "nominal m/z"}.get(kind, "ppm")
    fig = Figure(figsize=(10, 3.6), layout="constrained")
    ax = fig.subplots()
    ax.axhline(0, color="#8c9ba5", lw=.7)
    ax.vlines(predicted, 0, 1, color="#175d78", lw=1.6, label="Predicted positions")
    if observed:
        ax.vlines(observed, 0, -1, color="#ba5919", lw=1.6, label="Reported positions")
    for i, j in matches.items():
        ax.plot([predicted[i], observed[j]], [.15, -.15], color="#6c7881", lw=.7)
    if highlight in usable.index:
        ax.vlines(report.loc[highlight, "position"], 0, 1, color="#b51b69", lw=3)
    if kind != "EI":
        ax.invert_xaxis()
    ax.set(yticks=[], xlabel=unit, ylim=(-1.1 if observed else 0, 1.4),
           title=f"{kind} · equal markers, not intensities")
    ax.legend(ncol=2, loc="upper right", frameon=False)
    return fig, report, unmatched


def _show_overlay(mol, kind, observed, tolerance, model="", focus=0, jcamp="", *, linked=False,
                  solvent=None):
    from IPython.display import HTML, display
    from rdkit.Chem import Draw
    from ._spectra_workspace import _figure_html

    frame = _positions(mol, kind, model, solvent=solvent)
    if jcamp:
        from ._jcamp import _read_jcamp
        if observed:
            raise ValueError("Use a JCAMP file or manually entered positions, not both.")
        meta, x, y, observed = _read_jcamp(jcamp, kind)
        print("JCAMP:", meta.get("TITLE"), meta.get("ORIGIN"), meta.get("STATE", ""),
              "· Verify identity and conditions against the input structure.")
        if kind == "IR":
            print("Band prominence ≥5% of signal span. Gas-phase free O–H can occur near "
                  "3650 cm⁻¹ rather than the broad hydrogen-bonded estimate.")
            if meta.get("STATE", "").lower() == "gas":
                frame.loc[frame.environment == "O–H stretch", "position"] = 3650
        else:
            print("Verify electron ionization before interpreting EI candidates.")
    index = focus - 1
    if focus and ("atoms" not in frame or index not in frame.index):
        raise ValueError("Select an NMR row from this prediction, or set the row to zero.")
    fig, report, unmatched = _compare(frame, observed, kind, tolerance, index)
    if jcamp:
        ax = fig.axes[0]
        signal = y if kind == "EI" or meta["YUNITS"].upper() == "ABSORBANCE" else -y
        if kind == "IR":
            height = (signal - signal.min()) / (np.ptp(signal) or 1)
            ax.plot(x, -height, lw=1, color="#8f3b16")
        elif signal.max() > 0:
            ax.vlines(x, 0, -signal/signal.max(), color="#8f3b16", lw=2)
        if observed:
            ax.collections[1].set_alpha(.2)
        ax.set(ylim=(-1.1, 1.4), title=f"{kind} · estimates above, normalized measurement below")
    print("Structure:", Chem.MolToSmiles(mol))
    if focus:
        display(Draw.MolToImage(mol, size=(500, 300), highlightAtoms=list(frame.loc[index, "atoms"])))
    if observed:
        errors = report["Δ calc−obs"].dropna().abs()
        print(f"Within ±{tolerance:g}: {len(errors)}/{len(report)} predictions paired. "
              f"Unplaced: {report.position.isna().sum()}. Unpaired observations: {unmatched}")
        if len(errors):
            print(f"Mean absolute distance on paired positions only: {errors.mean():.4g} "
                  + {"IR": "cm⁻¹", "EI": "m/z"}.get(kind, "ppm"))
        print("Provisional one-to-one matches, not atom assignments.")
        if kind in ("1H", "13C"):
            print("Unpaired lines may be multiplet components. Check exchange, solvent, overlap and incomplete lists.")
        if kind == "1H":
            print("Exchangeable sites are displayed but excluded from pairing.")
    if kind == "EI":
        print("Nominal molecular ion and possible single cuts only. No intensity or ion survival prediction.")
    if model and kind in ("1H", "13C"):
        if solvent is not None:
            print("V2 solvent:", solvent or "pooled", "· Check method for solvent support or fallback.")
        print("Local estimates; support counts training structures. Rule ranges are reference only. "
              "CH₂ pairs are unordered; their individual couplings are unknown.")
    display(HTML(_figure_html(fig)))
    report.index += 1
    display(report)
    if linked and kind in ("1H", "13C"):
        try:
            from ._linked_peaks import _linked_peaks
            return _linked_peaks(mol, frame, kind)
        except ImportError:
            print("Use the row number to highlight atoms without the interactive widget.")
