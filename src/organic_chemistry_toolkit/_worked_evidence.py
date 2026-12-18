"""Worked answers from confirmed analytical evidence and exact starting stocks."""

from io import BytesIO

from rdkit import Chem


def _proton_answer(smiles):
    from .spectroscopy import predict_h_nmr
    from ._spectrum_plot import _plot_spectrum

    mol = Chem.MolFromSmiles(smiles)
    if len(Chem.GetMolFrags(mol)) != 1 or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("Use a single closed-shell molecule.")
    table = predict_h_nmr(mol)
    lines = ["Proton NMR prediction. Atom indices identify the atoms bearing H.",
             "For one set of n equivalent vicinal protons, first-order splitting gives n+1 lines. "
             "Exchange and overlapping environments can obscure this pattern."]
    peaks = []
    for row in table.itertuples():
        sites = ", ".join(map(str, row.atoms))
        if row.ppm_range is None or not isinstance(row.ppm_range, (list, tuple)):
            lines.append(f"Atoms {sites}: {row.H} H, shift unavailable.")
            continue
        lo, hi = row.ppm_range
        lines.append(f"Atoms {sites}: {row.H} H, {row.environment}, {lo:g}–{hi:g} ppm, {row.splitting}.")
        peaks.append((row.ppm, row.H, row.splitting))
    report = dict(task="proton nmr", limited=not peaks or len(peaks) != len(table))
    if any(" · face " in label for label in table.environment):
        lines.append("Face A/B denote different environments with shared possible atom indices. "
                     "The estimates do not assign their downfield order.")
    if any(a.GetAtomicNum() in (9, 15) for a in mol.GetAtoms()):
        report["limited"] = True
        lines.append("Coupling to fluorine or phosphorus is not included; the splitting may be incomplete.")
    if peaks:
        lines.append("Schematic positions and spacings only. Coincident estimates do not prove equivalence.")
        fig = _plot_spectrum("1H", peaks, integrate=True, expand=False)
        out = BytesIO()
        fig.savefig(out, format="png", dpi=120, bbox_inches="tight")
        fig.clear()
        report["spectrum_png"] = out.getvalue()
    else:
        lines.append("No supported proton signals to plot.")
    report["answer"] = "\n".join(lines)
    return report, report["answer"], [(smiles, "Proton assignments")]


def _spectra_answer(data):
    from ._spectra_workspace import _evidence_inputs
    from ._unknown_review import _review
    from .structure_search import solve_spectra

    inputs = _evidence_inputs(data)
    result = solve_spectra(**inputs, show=False)
    lines = [f"Spectroscopy: {result['status']}. Searched {result['searched']} structures.",
             result["scope"], result["note"]]
    if result["rejected"]:
        lines.append("Rejected: " + ", ".join(result["rejected"]))
    drawings = []
    if result["searched"]:
        leaders = result["leaders"]
        lines.append(f"{len(leaders)} leading candidate(s). A fit within this set does not prove identity.")
        evidence, suggestions = _review(result)
        for i, row in enumerate(evidence.itertuples(), 1):
            drawings.append((row.smiles, f"Candidate {i} / rank {row.rank}"))
            lines.extend([f"Candidate {i}: {row.smiles} (rank {row.rank}, penalty {row.penalty:g})",
                          row.evidence_for, row.conflicts_or_uncertainties])
            if row.smiles in leaders:
                assignments = result["assignments"]
                for peak in assignments[assignments.smiles == row.smiles].itertuples():
                    if peak.spectrum in ("1H", "13C") and peak.atoms and peak.issue != "missing peak":
                        atoms = ", ".join(map(str, peak.atoms))
                        label = "possible atom indices" if " · face " in str(peak.environment) else "atom indices"
                        lines.append(f"{peak.spectrum} peak {int(peak.peak)}: {label} {atoms}.")
        lines.extend("Next check: " + s for s in suggestions)
    else:
        lines.append("Check the formula and supply candidate structures if outside the search scope.")
    limited = result["status"] != "best fit" or bool(result["rejected"]) or result["searched"] < 2
    return {"limited": limited}, "\n".join(lines), drawings


def _stock_answer(data):
    from .route_planner import plan_retrosynthesis

    target, stocks = data
    result = plan_retrosynthesis(target, stocks, stock_only=True, strict_stereo=True,
                                 carbon_stock=True, max_steps=3, max_nodes=50, top=1, show=False)
    drawings = [(s, f"Stock {i}") for i, s in enumerate(stocks, 1)] + [(target, "Target")]
    lines = [f"Exact-stock search: {result['status']}.",
             "Up to three steps and 50 nodes. Stocks are reusable. Every target carbon must trace "
             "to a stock. Conditions and workup reagents are separate from structural inputs."]
    if result["limited"]:
        lines.append("Search capped. Other routes may exist.")
    if result["status"] == "already in stock":
        lines.append("The target matches an input exactly. No reaction is required.")
    elif result["status"] != "stock matched":
        lines.append("No verified route found within these limits. This does not rule out a synthesis.")
        return {"limited": True}, "\n".join(lines), drawings
    else:
        lines.append("One forward-checked proposal. Matching a product does not establish selectivity or yield.")
        for step in result["steps"].itertuples():
            if step.check != "exact_match" or step.stereo_scope != "exact":
                raise ValueError("Route does not meet the exact replay requirement.")
            lines.extend([f"Step {step.step}: {step.reaction}. {step.conditions}",
                          f"{' + '.join(step.inputs)} → {step.product}",
                          f"Forward replay: exact. Selectivity: {step.selectivity}."])
            lines.extend(s for s in (step.site_reason, step.stereo, *step.cautions) if s)
            drawings.append((step.product, f"Step {step.step}"))
    return {"limited": result["limited"]}, "\n".join(lines), drawings
