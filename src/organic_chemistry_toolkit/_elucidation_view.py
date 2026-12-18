"""Editable evidence and numbered assignments for the offline dashboard."""

from html import escape

from rdkit import Chem

from ._elucidation import _compare_candidates
from ._reaction_view import _drawing


_ESTERS = dict(candidates="CCOC(C)=O\nCCC(=O)OC", formula="C4H8O2", mass="88.05243")
_EXAMPLES = {
    "Distinguish two esters": dict(
        **_ESTERS, ir="1740", h_nmr="1.25 t 3; 2.05 s 3; 4.12 q 2", c_nmr="14 21 60 171",
        dept135="+1 +1 -1 0", ei_mz="43", COSY="1:3", HSQC="1:1 2:2 3:3", HMBC="2:4 3:4"),
    "Same formula and mass": _ESTERS,
    "Generate from symmetry": dict(formula="C3H6O", carbon_count="2", ir="1715",
                                   c_nmr="30 207", h_nmr="2.1 s 6", dept135="1 0"),
}
_LABELS = {
    "candidates": "Candidate SMILES", "formula": "Molecular formula", "dbe": "Known DBE",
    "ir": "IR bands (cm⁻¹)", "mass": "Neutral mass (Da)", "ei_mz": "EI fragments (m/z)",
    "h_nmr": "Proton peaks", "c_nmr": "Carbon peaks (ppm)", "dept135": "DEPT-135 phases",
    "COSY": "COSY H:H", "HSQC": "HSQC H:C", "HMBC": "HMBC H:C",
    "carbon_count": "Distinct carbon environments", "isotope_ratio": "M+2/M ratio",
}


def _parse_fields(values):
    def tokens(key):
        return values[key].replace(",", " ").split()

    h, links = [], []
    for row in values["h_nmr"].replace("\n", ";").split(";"):
        if row.strip():
            parts = row.split()
            if len(parts) != 3:
                raise ValueError("Use ppm splitting H-count; for example: 1.25 t 3; 4.12 q 2")
            h.append((float(parts[0]), parts[1], float(parts[2])))
    for mode in ("COSY", "HSQC", "HMBC"):
        for pair in tokens(mode):
            if pair.count(":") != 1:
                raise ValueError(f"Use {mode} peak pairs such as 1:2 2:3.")
            links.append((mode, *map(int, pair.split(":"))))
    return dict(
        candidates=values["candidates"].split(), formula=values["formula"].strip() or None,
        dbe=int(values["dbe"]) if values["dbe"].strip() else None,
        mass=float(values["mass"]) if values["mass"].strip() else None,
        ir=list(map(float, tokens("ir"))), ei_mz=list(map(int, tokens("ei_mz"))),
        h_nmr=h, c_nmr=list(map(float, tokens("c_nmr"))),
        dept135=[None if t == "?" else int(t) for t in tokens("dept135")] or None,
        correlations=links, partial=values["partial"],
        carbon_count=int(values["carbon_count"]) if values["carbon_count"].strip() else None,
        isotope_ratio=float(values["isotope_ratio"]) if values["isotope_ratio"].strip() else None,
    )


def _table(rows, columns):
    head = "".join(f"<th>{escape(k)}</th>" for k in columns)
    body = []
    for row in rows:
        cells = ["—" if row.get(k) is None else escape(str(row[k])) for k in columns]
        body.append("<tr><td>" + "</td><td>".join(cells) + "</td></tr>")
    return f"<div style='overflow:auto'><table><tr>{head}</tr>{''.join(body)}</table></div>"


def _elucidation_view(w, shared, field, button, line):
    example = field(w.Dropdown, "Elucidation example", options=list(_EXAMPLES))
    fields = {k: field(w.Textarea if k == "candidates" else w.Text, label)
              for k, label in _LABELS.items()}
    fields["partial"] = field(w.Checkbox, "Allow unlisted NMR peaks", value=True)
    load = button("Load evidence", "refresh")
    compare = button("Compare candidates", "play", True)
    output = w.VBox()

    def clear(_=None):
        if output.children:
            output.children = ()
            shared["result_callback"](None)

    def fill(_=None):
        clear()
        for k in _LABELS:
            fields[k].value = _EXAMPLES[example.value].get(k, "")
        fields["partial"].value = True

    def run(_):
        clear()
        try:
            inputs = _parse_fields({k: v.value for k, v in fields.items()})
            result = _compare_candidates(**inputs)
        except (ValueError, OverflowError) as exc:
            output.children = (w.HTML("<b>Check evidence:</b> " + escape(str(exc))),)
            return
        rows = result["candidates"]
        leaders = ", ".join(result["leaders"]) or "none"
        missing = ", ".join(result["missing"]) or "none"
        items = [w.HTML(f"<b>Comparison: {escape(result['status'])}</b> · Leaders: {escape(leaders)}"
                        f"<br>Missing: {escape(missing)}<br>{escape(result['note'])}")]
        if result["excluded"]:
            items.append(w.HTML("<b>Excluded</b>" + _table(
                result["excluded"], ["smiles", "formula", "dbe", "carbon_environments", "M+2/M", "reason"])))
        if rows:
            items.append(w.HTML(_table(rows, ["smiles", "formula", "dbe", "carbon_environments", "M+2/M", "penalty", "conflicts", "ei_matches"])))
            choice = field(w.Dropdown, "Inspect candidate", options=[r["smiles"] for r in rows])
            detail = w.VBox()

            def inspect(_=None):
                key = choice.value
                records = [r for r in result["assignments"] if r["smiles"] == key]
                drawing = w.Image(value=_drawing(Chem.MolFromSmiles(key), key, numbered=True), format="png")
                columns = ["spectrum", "peak", "observed", "dept135", "atoms", "environment",
                           "expected", "issue", "penalty"]
                detail.children = (drawing, w.HTML(_table(records, columns) if records else ""))

            choice.observe(inspect, "value")
            inspect()
            items.extend([choice, detail])
        output.children = tuple(items)
        shared["result_callback"](result)

    load.on_click(fill)
    compare.on_click(run)
    fill()
    for widget in fields.values():
        widget.observe(clear, "value")
    return w.VBox([
        w.HTML("<h3>Structure elucidation</h3>One SMILES per line, or leave blank to generate from formula. "
               "Optional filters: exact carbon symmetry count and M+2/M (fraction ±0.05). "
               "Formula determines DBE. Neutral monoisotopic mass uses a 5 ppm tolerance."),
        line(example, load), fields["candidates"], line(fields["formula"], fields["dbe"]),
        line(fields["carbon_count"], fields["isotope_ratio"]),
        line(fields["ir"], fields["mass"]), fields["ei_mz"],
        w.HTML("Separate numbers with spaces. Proton: ppm splitting H-count; e.g. 1.25 t 3; 4.12 q 2. "
               "DEPT: one phase per carbon (+1 CH/CH₃, −1 CH₂, 0 absent, ? unknown)."),
        fields["h_nmr"], line(fields["c_nmr"], fields["dept135"]), fields["partial"],
        w.HTML("Number each peak list from 1 in entry order. Enter observed pairs like 1:2 3:4."),
        line(fields["COSY"], fields["HSQC"]), fields["HMBC"], compare, output,
    ])
