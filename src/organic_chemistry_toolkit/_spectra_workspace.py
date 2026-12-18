"""Editable observed evidence, per-candidate assignments and peak-list viewer."""

from base64 import b64encode
from html import escape
from io import BytesIO
import re

from rdkit import Chem
from rdkit.Chem import Draw, rdMolDescriptors

from ._ir_evidence import IR_FEATURES
from ._spectrum_plot import _plot_links, _plot_spectrum, _read_peak_csv
from .spectroscopy import predict_c_nmr, predict_h_nmr, isotope_pattern
from .structure_search import solve_spectra


_EXAMPLES = {
    "Ester · connect proton and carbon peaks": dict(
        formula="C4H8O2", h="1.25 t 3\n2.05 s 3\n4.12 q 2", c="14, 21, 60, 171",
        ir="1740, 1240", dept="+ + - 0",
        links="COSY 1 3\nHSQC 1 1\nHSQC 2 2\nHSQC 3 3\nHMBC 2 4",
        pool="CCOC(C)=O\nCCC(=O)OC\nCC(=O)CCO",
        hint="H1 means the first line, not the highest shift. Remove the shortlist to try formula search.",
    ),
    "DEPT-135 · distinguish two alcohols": dict(
        formula="C3H8O", c="65", dept="-", partial=True, pool="CCCO\nCC(C)O",
        hint="Remove the minus sign to see the tie. A negative DEPT-135 signal suggests CH₂.",
    ),
    "CHMB42 · alcohol IR choices": dict(
        ir="3320, 2950, 1050", pool="CCC=C\nCCCCO\nC=CCCO\nCCCC(=O)O\nCCCOC",
        hint="Positive bands alone leave two choices. If the terminal alkene pattern was checked and absent, select it below.",
    ),
    "CHMB42 · aldehyde IR choices": dict(
        ir="2950, 2820, 2720, 1725", pool="O=C1CCCCC1\nO=CCc1ccccc1\nNC(=O)c1ccccc1\nCCC(C)C=O\nCCC(N)=O",
        hint="Compare positive bands alone with an explicitly absent aromatic ring pattern.",
    ),
    "CHMB42 · aromatic unknown": dict(
        formula="C8H10O", h="7.2 m 5\n4.15 exchange 1\n3.7 t 2\n2.7 t 2",
        c="140.2, 128.4, 127.9, 125.7, 68.5, 44.6", ir="3350, 1600",
        hint="The 5 H multiplet is a combined envelope. Inspect the highlighted aromatic sites.",
    ),
    "Aromatic overlap · two envelopes": dict(
        formula="C12H12O2", h="1.43 s 6\n5.82 s 1\n7.35 m 3\n7.68 m 2", ir="1604, 1705",
        pool="CC1COC(c2ccccc2)=CC1=O\nCC1(C)OC(c2ccccc2)=CC1=O\nCC1(C)OC=C(c2ccccc2)C1=O",
        hint="Compare the 3H and 2H multiplets. More than one grouping fits. Check whether a unique structure follows.",
    ),
    "Mass · isomers and isotope peaks": dict(
        mass="78.023628", pool="CCCl\nCCCCl\nCC(Cl)C",
        hint="Neutral mass cannot distinguish two chloropropanes. Add a 1H line ‘1.5 d 6’ and allow partial lists.",
    ),
    "EI · distinguish alcohol isomers": dict(formula="C3H8O", pool="CCCO\nCC(C)O",
        mass="60.057515", ir="3350", ei="31",
        hint="Try m/z 45 instead of 31. More than one formal cleavage can give the same mass. "
             "A modeled pathway does not establish peak intensity."),
    "Blank investigation": dict(hint="Enter a formula or paste candidate SMILES. Add only evidence you have."),
}


def _tokens(raw):
    return [x for x in re.split(r"[\s,;]+", raw.strip()) if x]


def _inputs(fields):
    return _evidence_inputs({key: control.value for key, control in fields.items()})


def _evidence_inputs(data):
    values = dict.fromkeys(("formula", "pool", "h", "c", "dept", "links", "ir", "mass", "ei"), "")
    values.update(partial=False, ppm=5, absent=(), top=5)
    values.update(data)
    protons, links = [], []
    for key, rows in (("h", protons), ("links", links)):
        for n, line in enumerate(values[key].splitlines(), 1):
            if not line.strip():
                continue
            try:
                a, b, c = _tokens(line)
                rows.append((float(a), b.lower(), float(c)) if key == "h" else (a.upper(), int(b), int(c)))
            except ValueError:
                label = "¹H peaks" if key == "h" else "Cross-peaks"
                raise ValueError(f"Check {label} line {n}.") from None
    phases = {"+": 1, "+1": 1, "1": 1, "-": -1, "−": -1, "-1": -1, "0": 0, "?": None}
    try:
        dept = [phases[x] for x in _tokens(values["dept"])]
    except KeyError:
        raise ValueError("Use +, -, 0 or ? for each carbon in order.") from None
    return dict(formula=values["formula"].strip() or None, h_nmr=protons or None,
                c_nmr=list(map(float, _tokens(values["c"]))) or None,
                 ir=list(map(float, _tokens(values["ir"]))) or None,
                 ei_mz=list(map(float, _tokens(values["ei"]))) or None,
                candidates=_tokens(values["pool"]) or None, partial=values["partial"],
                correlations=links or None, dept135=dept or None, absent=list(values["absent"]) or None,
                mass=float(values["mass"]) if values["mass"].strip() else None,
                ppm=values["ppm"], top=values["top"])


def _interactive_html(w, on_pick):
    """Keep the ordinary HTML renderer available without a widget extension."""
    try:
        import anywidget
        import traitlets
    except ImportError:
        return w.HTML()

    class _Picker(anywidget.AnyWidget):
        value = traitlets.Unicode().tag(sync=True)
        _esm = """
        export function render({model, el}) {
          const update = () => { el.innerHTML = model.get("value"); };
          const pick = event => {
            const target = event.target.closest("[data-pick]");
            if (target) model.send({pick: target.dataset.pick});
          };
          update();
          model.on("change:value", update);
          el.addEventListener("click", pick);
          return () => {
            model.off("change:value", update);
            el.removeEventListener("click", pick);
          };
        }
        """

    widget = _Picker()
    widget.on_msg(lambda _, msg, buffers: on_pick(msg.get("pick", "")))
    return widget


def _figure_html(fig, targets=()):
    """Overlay transparent hit regions in the saved image's pixel coordinates."""
    from matplotlib import rc_context

    image = BytesIO()
    fig.set_dpi(105)
    with rc_context({"savefig.bbox": None}):
        fig.savefig(image, format="png", dpi=105)
    data = b64encode(image.getvalue()).decode()
    html = ('<div style="position:relative;width:100%">'
            f'<img style="display:block;width:100%" alt="Spectral peak diagram" src="data:image/png;base64,{data}">')
    ax = fig.axes[0]
    width, height = fig.bbox.size
    for x, y, key in targets:
        px, py = ax.transData.transform((x, y or 0))
        if not ax.bbox.xmin <= px <= ax.bbox.xmax:
            continue
        top = height - (ax.bbox.ymax if y is None else py + 12)
        size = ax.bbox.height if y is None else 24
        html += (f'<span data-pick="{key}" style="position:absolute;cursor:pointer;'
                 f'left:{100 * px / width}%;top:{100 * top / height}%;transform:translateX(-50%);'
                 f'width:16px;height:{100 * size / height}%"></span>')
    return html + "</div>"


def _drawing(smiles, atoms, selectable=()):
    mol = Chem.MolFromSmiles(smiles)
    drawer = Draw.rdMolDraw2D.MolDraw2DSVG(380, 215)
    drawer.drawOptions().addAtomIndices = True
    drawer.DrawMolecule(mol, highlightAtoms=list(dict.fromkeys(atoms)))
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText().split("?>")[-1]
    targets = []
    for i in selectable:
        point = drawer.GetDrawCoords(i)
        targets.append(f'<circle cx="{point.x}" cy="{point.y}" r="13" fill="transparent" '
                       f'style="cursor:pointer" data-pick="atom:{i}"><title>Atom {i}</title></circle>')
    return svg.replace("</svg>", "".join(targets) + "</svg>")


def _nmr_pair(kind, inputs, smiles, rows, row, zoom):
    """Compare like axes; link by assignment atoms, never nearest ppm."""
    proton = kind == "1H"
    supplied = ([(x, area, label) for x, label, area in inputs["h_nmr"]] if proton
                else [(x, 1) for x in inputs["c_nmr"]])
    mol = Chem.MolFromSmiles(smiles)
    table = predict_h_nmr(mol) if proton else predict_c_nmr(mol)
    sites = list(table.dropna(subset=["ppm"]).itertuples())
    predicted = [(s.ppm, s.H, s.splitting) if proton else (s.ppm, 1) for s in sites]
    series = rows[rows.spectrum == kind]
    observed_keys = {int(r.peak) - 1: i for i, r in series.iterrows() if r.peak > 0}
    assigned = {a: i for i, r in series.iterrows() for a in r.atoms}
    predicted_keys = {j: assigned[s.atoms[0]] for j, s in enumerate(sites) if s.atoms[0] in assigned}
    positions = [p[0] for p in supplied + predicted]
    high, low = max(positions), min(positions)
    padding = max(0.15 if proton else 2, (high - low) * 0.1)
    window = (high + padding, low - padding)
    center = next((p[0] for j, p in enumerate(predicted) if predicted_keys.get(j) == row.name), None)
    if row.peak > 0:
        center = supplied[int(row.peak) - 1][0]
    if zoom > 1 and center is not None:
        half = (window[0] - window[1]) / (2 * zoom)
        window = center + half, center - half

    def panel(label, peaks, keys):
        html = f'<div style="flex:1;min-width:0"><b>{label}</b>'
        if peaks:
            selected = next((j for j, i in keys.items() if i == row.name), None)
            fig = _plot_spectrum(kind, peaks, selected=selected, window=window, expand=False,
                                 integrate=proton)
            targets = [(peaks[j][0], None, f"row:{i}") for j, i in keys.items()]
            html += _figure_html(fig, targets)
        else:
            html += "<p>No estimated shifts.</p>"
        return html + "</div>"

    title = "Predicted · range midpoints"
    if proton and any(s.environment == "aromatic" for s in sites):
        title = "Predicted · estimated shifts"
    return ('<div style="display:flex;gap:8px">' + panel("Supplied", supplied, observed_keys)
            + panel(title, predicted, predicted_keys) + "</div>"
            "<small>Shared ppm window; independent vertical scales. Unknown predicted shifts omitted. "
            "For overlapping peaks use Assignment. "
            + ("Purple steps sum H counts; one predicted group marked per assignment." if proton else
               "Equal stick heights do not represent measured intensities.") + "</small>")


def _comparison(result):
    """Use the same canonical numbering as the assignment rows."""
    rows = []
    for r in result["candidates"].itertuples():
        mol = Chem.MolFromSmiles(r.smiles)
        carbon = predict_c_nmr(mol)
        rows.append(dict(structure=r.smiles, penalty=r.penalty, issues=r.conflicts,
                         formula=rdMolDescriptors.CalcMolFormula(mol),
                         **{"neutral Da": round(rdMolDescriptors.CalcExactMolWt(mol), 6),
                            "¹H groups": len(predict_h_nmr(mol)), "¹³C groups": len(carbon),
                             "CH₂ groups": int((carbon.attached_H == 2).sum())}))
        if hasattr(r, "ei_matches"):
            rows[-1]["EI matches"] = r.ei_matches
    import pandas as pd
    return pd.DataFrame(rows).to_html(index=False, border=0, classes="dataframe")


def _workbench(w, field, text, select, button, line, check, shared, ui, prediction, coupled, lookup):
    tabs = w.Tab()
    preset = select("Investigation", list(_EXAMPLES))
    restore = button("Restore investigation", "undo")
    help_text, status, summary, download = (w.HTML() for _ in range(4))
    fields = {
        "formula": text("Formula"),
        "pool": field(w.Textarea, "Candidate SMILES", rows=4, placeholder="One per line or blank for formula search"),
        "h": field(w.Textarea, "¹H peaks", rows=4, placeholder="ppm, splitting, H count per line"),
        "c": text("¹³C ppm"),
        "dept": text("DEPT-135"),
        "links": field(w.Textarea, "Cross-peaks", rows=4, placeholder="HSQC 1 2"),
        "ir": text("IR cm⁻¹"),
        "absent": field(w.SelectMultiple, "Checked absent", options=[(v, k) for k, v in IR_FEATURES.items()], rows=4),
        "mass": text("Neutral exact mass (Da)"),
        "ei": text("EI fragments (m/z)"),
        "ppm": field(w.BoundedFloatText, "Mass tolerance (ppm)", min=0.001, max=10000, value=5),
        "partial": check("Allow partial NMR lists"),
        "top": field(w.BoundedIntText, "Show candidates", min=1, max=100, value=5),
    }
    solve = button("Compare structures", "search", True)
    find = button("Find CHNO formulas", "search")
    formulas = select("Mass matches", [])
    apply = button("Use formula", "check")
    apply.disabled = True
    mass_note = w.HTML()

    def clear_matches(*_):
        formulas.options = ()
        apply.disabled = True
        mass_note.value = ""

    def find_formulas(_):
        from .spectroscopy import formula_from_mass
        clear_matches()
        try:
            table = formula_from_mass(float(fields["mass"].value), fields["ppm"].value)
        except (ValueError, OverflowError):
            mass_note.value = "Enter a positive neutral monoisotopic mass in Da, not an ion m/z."
            return
        formulas.options = [(f"{r.formula} · {r.error_ppm:+.3f} ppm · DBE {r.DBE:g}", r.formula)
                            for r in table.head(100).itertuples()]
        if formulas.options:
            formulas.index = 0
            apply.disabled = False
        mass_note.value = (f"{len(table)} matches (up to 100 shown) · neutral CHNO only, "
                           "C≤40 H≤82 N≤6 O≤12. Use formula replaces the formula but keeps any "
                           "candidate list. Clear that list for bounded structure generation.")

    def use_formula(_):
        if formulas.value:
            fields["formula"].value = formulas.value

    find.on_click(find_formulas)
    apply.on_click(use_formula)
    for key in ("mass", "ppm"):
        fields[key].observe(clear_matches, "value")
    clear = button("Clear absences", "eraser")
    clear.on_click(lambda _: setattr(fields["absent"], "value", ()))
    candidate = select("Inspect structure", [])
    signal = select("Assignment", [])
    atom = select("Assigned atom", [])
    cross = select("2D peak", [])
    zoom = select("Comparison zoom", [("Full", 1), ("2×", 2), ("5×", 5), ("20×", 20)])
    linked = w.HTML()
    navigation = line(atom, cross, zoom)
    syncing = False
    rows = None

    def pick(key):
        if not isinstance(key, str) or result is None:
            return
        source, _, index = key.partition(":")
        if not index.isdecimal() or len(index) > 10:
            return
        i = int(index)
        if source == "row" and i in rows.index:
            signal.value = i
        elif source == "atom" and any(i == a for _, a in atom.options):
            choose_atom(i)

    picker = _interactive_html(w, pick)
    clickable = check("Enable plot and atom clicks", not isinstance(picker, w.HTML))
    if not clickable.value:
        clickable.layout.display = "none"
    static = w.HTML()
    detail = w.Box([picker], layout=w.Layout(width="100%"))
    picker.layout.width = static.layout.width = "100%"
    navigation.children += (clickable,)

    def render_detail(body):
        if clickable.value:
            picker.value = body
            static.value = ""
            detail.children = (picker,)
        else:
            static.value = body.replace("cursor:pointer", "pointer-events:none")
            picker.value = ""
            detail.children = (static,)

    clickable.observe(lambda _: render_detail(detail.children[0].value), names="value")
    predict = button("Predict this structure", "arrow-right")
    predict.disabled = True
    result, inputs = None, None

    def invalidate(*_):
        nonlocal result, rows
        if result is not None and ui.last_result is result:
            ui.last_result = None
        result = None
        rows = None
        navigation.layout.display = "none"
        atom.options = cross.options = ()
        linked.value = ""
        predict.disabled = True
        candidate.options = signal.options = ()
        summary.value = status.value = download.value = ""
        render_detail("")

    def load(*_):
        invalidate()
        clear_matches()
        data = _EXAMPLES[preset.value]
        help_text.value = "<i>" + escape(data["hint"]) + "</i>"
        defaults = dict(partial=False, absent=(), top=5, ppm=5)
        for key, control in fields.items():
            control.value = data.get(key, defaults.get(key, ""))

    def inspect(*_):
        nonlocal syncing
        if syncing or result is None or signal.value is None or not candidate.value:
            return
        row = result["assignments"].loc[signal.value]
        if row.smiles != candidate.value:
            return
        atoms = row.get("atoms")
        atoms = atoms if isinstance(atoms, tuple) else ()
        kind = row.spectrum
        syncing = True
        try:
            if atom.value not in atoms:
                atom.value = atoms[0] if atoms else None
            cross.value = signal.value if kind in ("COSY", "HSQC", "HMBC") else None
            zoom.layout.display = "" if kind in ("1H", "13C") else "none"
        finally:
            syncing = False
        related = [f"{r.spectrum} {r.observed}" for _, r in rows.iterrows()
                   if isinstance(r.get("atoms"), tuple) and atom.value in r.atoms]
        linked.value = (f"Atom {atom.value} · " + escape(" · ".join(related)) if related else "")
        body = _drawing(candidate.value, atoms, [i for _, i in atom.options])
        reason = row.issue or "Compatible with the entered observation under this model."
        body += f"<p><b>{escape(str(row.environment))}</b> · {escape(reason)} · penalty {row.penalty:g}</p>"
        if kind in ("COSY", "HSQC", "HMBC"):
            targets = []
            for key, link in rows[rows.spectrum == kind].iterrows():
                i, j = link.observed
                x = inputs["h_nmr"][i - 1][0]
                y = inputs["h_nmr"][j - 1][0] if kind == "COSY" else inputs["c_nmr"][j - 1]
                targets.append((x, y, f"row:{key}"))
                if kind == "COSY":
                    targets.append((y, x, f"row:{key}"))
            body += _figure_html(_plot_links(kind, inputs["correlations"], inputs["h_nmr"],
                                             inputs["c_nmr"], row.observed), targets)
        elif kind == "EI":
            peaks = [(v, 1) for v in inputs["ei_mz"]]
            body += "<p>Nominal positions only. Highlighted atoms mark possible cleavage bonds.</p>"
            body += _figure_html(_plot_spectrum("MS", peaks, selected=int(row.peak)-1))
        elif kind == "MS":
            pattern = isotope_pattern(candidate.value, max_shift=4, show=False)
            peaks = [(r.nominal_mass, r.relative) for r in pattern.itertuples() if r.relative > 0]
            body += "<b>Predicted neutral isotope envelope · nominal masses, not fragments</b>"
            fig = _plot_spectrum("MS", peaks)
            fig.axes[0].set(xlabel="Neutral nominal mass / Da", xlim=(peaks[0][0] - 1, peaks[-1][0] + 1))
            body += _figure_html(fig)
        elif kind in ("1H", "13C"):
            if kind == "1H" and (row.get("envelope_partitions") or 0) > 1:
                body += f"<p>{int(row.envelope_partitions)} aromatic groupings fit. One is highlighted.</p>"
            body += _nmr_pair(kind, inputs, candidate.value, rows, row, zoom.value)
        elif kind == "IR" and row.peak > 0:
            peaks = [(x, 1) for x in inputs["ir"]]
            body += "<p>Positions only. Band widths and intensities here are illustrative.</p>"
            if any(not 400 <= x <= 4000 for x, _ in peaks):
                body += "<p>Plot unavailable: check that all mid-IR bands are in 400–4000 cm⁻¹.</p>"
            else:
                body += _figure_html(_plot_spectrum(kind, peaks, selected=int(row.peak) - 1))
        body += rows.drop(columns="smiles").to_html(index=False, na_rep="", border=0)
        render_detail(body)

    def choose_atom(i):
        if syncing or rows is None or i is None:
            return
        matches = [k for k, r in rows.iterrows() if isinstance(r.get("atoms"), tuple) and i in r.atoms]
        kind = rows.loc[signal.value].spectrum
        target = next((k for k in matches if rows.loc[k].spectrum == kind), matches[0])
        if atom.value != i:
            atom.value = i
        elif signal.value == target:
            inspect()
        else:
            signal.value = target

    def choose_cross(change):
        if not syncing and rows is not None and change.new is not None:
            signal.value = change.new

    def choose(*_):
        nonlocal rows, syncing
        if not candidate.value or result is None:
            return
        table = result["assignments"]
        rows = table[table.smiles == candidate.value]
        indices = sorted({a for _, r in rows.iterrows() if isinstance(r.get("atoms"), tuple) for a in r.atoms})
        links = [(f"{r.spectrum} · {r.observed}", i) for i, r in rows.iterrows()
                 if r.spectrum in ("COSY", "HSQC", "HMBC")]
        syncing = True
        try:
            navigation.layout.display = "flex"
            atom.options = [(f"Atom {i}", i) for i in indices]
            atom.layout.display = "" if indices else "none"
            cross.options = links
            cross.layout.display = "" if links else "none"
            zoom.index = 0
            signal.options = [(f"{r.spectrum} · {r.observed} · {r.environment or 'unassigned'}", i)
                              for i, r in rows.iterrows()]
            signal.index = 0
        finally:
            syncing = False
        predict.disabled = False
        inspect()

    def predict_selected(_):
        shared["spectral_molecule"].value = candidate.value
        prediction.clear_previous()
        tabs.selected_index = 2

    def calculate(_):
        nonlocal result, inputs
        invalidate()
        solve.disabled = True
        try:
            inputs = _inputs(fields)
            result = solve_spectra(**inputs)
            ui.last_result = result
            status.value = (f"<b>{escape(result['status'])}</b> · searched {result['searched']} · "
                            f"leaders: {escape(', '.join(result['leaders']) or 'none')}<br>"
                            f"{escape(result['scope'])} {escape(result['note'])}")
            if result["rejected"]:
                status.value += "<br>Rejected: " + escape(", ".join(result["rejected"]))
            if not result["searched"]:
                return
            summary.value = _comparison(result)
            from ._unknown_review import _review
            evidence, suggestions = _review(result)
            summary.value += ("<details open><summary><b>Evidence and next checks</b></summary>"
                              + evidence.to_html(index=False, border=0, na_rep="", escape=True)
                              + "<ul>" + "".join(f"<li>{escape(s)}</li>" for s in suggestions)
                              + "</ul></details>")
            csv = b64encode(result["assignments"].to_csv(index=False).encode("utf-8-sig")).decode()
            call = ", ".join(f"{k}={v!r}" for k, v in inputs.items() if v is not None or k == "formula")
            download.value = (f'<a download="assignments.csv" href="data:text/csv;base64,{csv}">Download assignments</a>'
                              '<details><summary>Reproduce in Python</summary><pre style="white-space:pre-wrap">'
                              f'import organic_chemistry_toolkit as octk\nresult = octk.solve_spectra({escape(call)})</pre></details>')
            candidate.options = result["candidates"].smiles.tolist()
            candidate.index = 0
        except (ValueError, TypeError, RuntimeError, OverflowError) as exc:
            invalidate()
            status.value = "<b>Check inputs:</b> " + escape(str(exc))
        finally:
            solve.disabled = False

    for control in fields.values():
        control.observe(invalidate, names="value")
    candidate.observe(choose, names="value")
    signal.observe(inspect, names="value")
    atom.observe(lambda change: choose_atom(change.new), names="value")
    cross.observe(choose_cross, names="value")
    zoom.observe(inspect, names="value")
    solve.on_click(calculate)
    predict.on_click(predict_selected)
    preset.observe(load, names="value")
    restore.on_click(load)
    load()
    results = w.VBox([status, summary, download, line(candidate, signal, predict), navigation, linked, detail],
                     layout=w.Layout(overflow="auto", width="100%"))
    editor = w.VBox([
        line(preset, restore), help_text, line(fields["formula"], fields["pool"]),
        w.HTML("<b>NMR</b> · One proton signal per line: ppm, splitting (or ?), absolute H count. "
               "Number peaks in input order from 1. COSY uses H H; HSQC and HMBC use H C."),
        line(fields["h"], fields["links"]), line(fields["c"], fields["dept"]),
        w.HTML("DEPT-135 in carbon order: + CH/CH₃, − CH₂, 0 absent, ? unknown."),
        line(fields["partial"]), w.HTML("<b>IR and mass</b> · Only select patterns you inspected and did not find."),
        line(fields["ir"], fields["absent"], clear), line(fields["mass"], fields["ppm"]),
        line(fields["ei"]), w.HTML("Enter distinct nominal EI fragment masses, excluding molecular and isotope "
                                   "peaks. Formal cleavages break ties only; no intensity prediction."),
        line(find, formulas, apply), mass_note,
        line(solve, fields["top"]), results,
    ])

    def add_candidate(smiles):
        tabs.selected_index = 0
        pool = fields["pool"]
        pool.value = "\n".join(dict.fromkeys([*_tokens(pool.value), smiles]))

    shared["add_spectral_candidate"] = add_candidate

    def transfer(kind, values, overlay, keep):
        if overlay:
            shared["overlay_positions"](kind, [r[0] for r in values])
            return
        if not keep:
            preset.value = "Blank investigation"
            load()
        if kind == "1H":
            fields["h"].value = "\n".join(f"{x:g} {label} {n:g}" for x, label, n in values)
        else:
            key = "c" if kind == "13C" else "ir"
            fields[key].value = ", ".join(f"{r[0]:g}" for r in values)
        if kind == "13C":
            fields["dept"].value = ""
        if kind != "IR":
            fields["links"].value = ""
            fields["partial"].value = True
        else:
            fields["absent"].value = ()
        tabs.selected_index = 0

    from ._image_lab import _image_lab
    shared["image_panel"], preview_image = _image_lab(w, field, select, button, line, check, transfer)

    def open_image(file):
        tabs.selected_index = tabs.titles.index("Read image")
        preview_image(file)

    def open_evidence(data):
        preset.value = "Blank investigation"
        load()
        for key, value in data.items():
            fields[key].value = value
        tabs.selected_index = 0

    shared.update(open_image=open_image, open_evidence=open_evidence)
    viewer = _peak_viewer(w, field, select, button, line, fields, tabs)
    tabs.children = (editor, viewer, prediction, coupled, lookup)
    for i, label in enumerate(("Compare unknowns", "Peak viewer", "Predict from structure", "Coupled CH₂",
                               "PubChem spectra")):
        tabs.set_title(i, label)
    tabs.selected_index = 0
    return tabs


def _peak_viewer(w, field, select, button, line, fields, tabs):
    from ._ir_plot import _ir_bands

    examples = {
        "1H": "ppm,integral,splitting\n1.25,3,t\n2.05,3,s\n4.12,2,q",
        "13C": "ppm,intensity\n171,27\n60,55\n21,94\n14,100",
        "MS": "m/z,intensity\n29,24\n43,100\n61,17\n70,12\n88,6",
        "trace": "",
    }
    structures = {"Ethanol": "CCO", "2-Butanone": "CCC(C)=O", "Ethyl benzoate": "CCOC(=O)c1ccccc1",
                  "Hexanoic acid": "CCCCCC(=O)O", "1-Octene": "C=CCCCCCC", "1-Hexyne": "C#CCCCC",
                  "Toluene": "Cc1ccccc1", "Butanal": "CCCC=O"}
    kind = select("Spectrum", ["1H", "13C", "IR", "MS"])
    frequency = field(w.BoundedIntText, "¹H frequency (MHz)", min=1, max=10000, value=400)
    mode = select("IR data", ["Peak list", "Measured trace (%T)"])
    example = select("IR example", list(structures))
    load = button("Load IR example", "refresh")
    presets = line(example, load)
    hint = w.HTML()
    raw = field(w.Textarea, "Peak data", rows=6, value=examples["1H"])
    number = field(w.BoundedIntText, "Highlight row", value=1, min=1, max=10000)
    plot = button("Plot peaks", "line-chart", True)
    send = button("Use peak list", "arrow-right")
    zoom = select("Zoom around row", [("Full", 1), ("2×", 2), ("5×", 5), ("20×", 20), ("100×", 100)])
    j1 = field(w.FloatSlider, "J₁ (Hz)", min=0.1, max=30, step=0.1, value=7, continuous_update=False)
    j2 = field(w.FloatSlider, "J₂ (Hz)", min=0.1, max=30, step=0.1, value=2, continuous_update=False)
    width = field(w.FloatSlider, "Linewidth (Hz)", min=0.1, max=10, step=0.1, value=0.7, continuous_update=False)
    integral = w.Checkbox(description="Show integral", value=True, indent=False)
    settings = line(j1, j2, width, integral)
    out = w.HTML()
    drafts = {}
    current = "1H"

    samples = {}
    for name, smiles in structures.items():
        bands = _ir_bands(Chem.MolFromSmiles(smiles))
        data = "cm-1,intensity,FWHM\n" + "\n".join(f"{x},{a},{width}" for x, a, width, _ in bands)
        samples[name] = data, bands
    examples["IR"] = samples["Ethanol"][0]

    def display_plot(fig, peaks):
        if zoom.value > 1 and kind.value == "IR":
            ax = fig.axes[0]
            center = peaks[number.value - 1][0]
            left, right = ax.get_xlim()
            half = (left - right) / (2 * zoom.value)
            ax.set_xlim(center + half, center - half)
        out.value = _figure_html(fig)

    def show(action):
        try:
            trace = current == "trace"
            peaks = _read_peak_csv(raw.value, ir=kind.value == "IR", measured=trace, proton=current == "1H")
            if action is send:
                if trace:
                    raise ValueError("Transfer a resolved peak list instead of a trace.")
                if len(peaks) > 100:
                    raise ValueError("Select at most 100 resolved peaks for assignment.")
                if kind.value == "MS":
                    if any(not float(p[0]).is_integer() or p[0] <= 0 for p in peaks):
                        raise ValueError("Transfer only selected nominal integer EI fragments.")
                    fields["ei"].value = ", ".join(str(int(p[0])) for p in peaks)
                elif kind.value == "1H":
                    fields["h"].value = "\n".join(
                        f"{p[0]} {p[2] if len(p) == 3 else '?'} {p[1]}" for p in peaks)
                else:
                    key = "ir" if kind.value == "IR" else "c"
                    fields[key].value = ", ".join(str(row[0]) for row in peaks)
                    if key == "c":
                        fields["dept"].value = ""
                if kind.value in ("1H", "13C"):
                    fields["links"].value = ""
                tabs.selected_index = 0
                return
            if current == "IR":
                for name, (data, bands) in samples.items():
                    if raw.value == data:
                        from matplotlib.figure import Figure
                        from ._ir_plot import _draw_ir
                        if number.value > len(bands):
                            raise ValueError(f"Choose a highlight row from 1 to {len(bands)}.")
                        fig = Figure(figsize=(11, 4.6), layout="constrained")
                        _draw_ir(fig.subplots(), bands, selected=number.value - 1,
                                 title=f"Simulated IR · {name}")
                        display_plot(fig, peaks)
                        return
            fig = _plot_spectrum(kind.value, peaks, selected=number.value - 1,
                                 measured=trace, frequency=frequency.value, couplings=(j1.value, j2.value),
                                 linewidth=width.value, integrate=integral.value, zoom=zoom.value)
            display_plot(fig, peaks)
        except ValueError as exc:
            out.value = escape(str(exc))

    def clear(*_):
        out.value = ""

    switching = False

    def switch(*_):
        nonlocal current, switching
        drafts[current] = raw.value, number.value, zoom.value
        ir = kind.value == "IR"
        current = "trace" if ir and mode.index == 1 else kind.value
        mode.layout.display = "" if ir else "none"
        frequency.layout.display = "" if current == "1H" else "none"
        settings.layout.display = "flex" if current == "1H" else "none"
        presets.layout.display = "" if current == "IR" else "none"
        send.disabled = current == "trace"
        hint.value = {
            "IR": "Mid-IR: 400–4000 cm⁻¹, positive relative absorbance, optional full width at half maximum (cm⁻¹). "
                  "Load an example to replace the list. Simulated depths and widths are illustrative.",
            "trace": "Paste wavenumber (400–4000 cm⁻¹) and measured % transmittance (0–100). "
                     "Points are connected directly. No broadening or peak picking.",
            "1H": "Enter ppm, H count and optional splitting (s, d, t, q, quint, sext, sept, oct, dd, dt, td, dq). "
                  "Use ? for unknown or m for unresolved. Expanded signals are scaled individually. "
                  "J₁ and J₂ set illustrative first-order spacings (J₂ for compound patterns); "
                  "linewidth is the expanded trace FWHM. Purple steps sum entered H counts.",
            "13C": "Paste ppm and positive relative intensity, one signal per row.",
            "MS": "Paste m/z and positive relative intensity. For transfer select nominal EI fragments "
                  "only; remove molecular and isotope peaks. Intensities are for display only.",
        }[current]
        switching = True
        try:
            raw.value, number.value, zoom.value = drafts.get(current, (examples[current], 1, 1))
        finally:
            switching = False
        clear()
        if (ir or current == "1H") and raw.value.strip():
            show(plot)

    def load_example(_):
        raw.value = samples[example.value][0]
        number.value = 1
        show(plot)

    raw.observe(clear, names="value")
    for control in (number, frequency, zoom, j1, j2, width, integral):
        control.observe(lambda _: None if switching else show(plot), names="value")
    for control in (kind, mode):
        control.observe(switch, names="value")
    load.on_click(load_example)
    plot.on_click(show)
    send.on_click(show)
    switch()
    return w.VBox([w.HTML("Paste CSV or tab-separated data. Use peak list replaces that spectrum, "
                         "clears dependent NMR links and resets DEPT when replacing ¹³C."),
                   line(kind, mode, frequency), presets, hint, raw, settings, line(number, zoom, plot, send), out])
