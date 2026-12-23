"""Editable electronic evidence, mechanism exploration and energetics."""

from html import escape

from ._electronic import _electronic_map
from ._elucidation_view import _table
from ._energetics import _thermo, _transfer_ranges, _xtb
from ._experimental_rank import _rank_ligands, _SOLVENTS, _REAGENTS, _SCOPE
from ._path_review import _review_search
from ._reaction_view import _drawing, _parse


_examples = {
    "Substitution or elimination": "CCBr.[OH-]",
    "Resonance in an amide": "C=CC(=O)N",
    "Proton transfer": "CC(=O)O.CN",
    "Addition and proton transfer": "CC=O.[C-]#N.O",
    "Rearrangement and capture": "CC(C)[CH2+].O",
    "Ring closure with inversion": "[O-]CCC[C@H](Br)C",
    "Ammonium before workup": "NCCCCBr",
    "Ester hydrolysis with labelled hydroxide": "CC(=O)OCC.[Na+].[18OH-]",
    "Ester aminolysis": "CCOC(=O)c1ccccc1.CN",
}


def _reasoning_view(w, shared, field, button, line):
    example = field(w.Dropdown, "Reasoning example", options=list(_examples))
    mixture = field(w.Text, "Mixture SMILES", value=_examples[example.value])
    load = button("Load mixture", "refresh")
    analyze = button("Map electrons", "search", True)
    discover = button("Discover paths", "play", True)
    steps = field(w.BoundedIntText, "Move depth", min=1, max=6, value=2)
    states = field(w.BoundedIntText, "State cap", min=1, max=500, value=60)
    expected = field(w.Text, "Expected component", placeholder="Optional SMILES, checked after search")
    examples = field(w.Textarea, "Training rows", placeholder="CCCBr.[OH-] | substitution | +")
    temp = field(w.FloatText, "Temperature °C", value=25)
    solvent = field(w.Text, "Medium label", placeholder="No solvent correction")
    acid = field(w.Text, "pKa acid / conjugate acid", placeholder="4.76 10.64")
    products = field(w.Text, "Product ΔG A B", value="-10 -20")
    barriers = field(w.Text, "Barrier ΔG A B", value="45 55")
    calculate = button("Compare energies", "calculator")
    single = button("Run local xTB", "cube")
    liquid = field(w.Dropdown, "Screen solvent", options=_SOLVENTS, value="THF")
    additive = field(w.Dropdown, "Screen reagent", options=_REAGENTS, value="K3PO4")
    rank = button("Compare ligands", "list")
    output = w.VBox()

    def clear(_=None):
        if output.children:
            output.children = ()
            shared["result_callback"](None)

    def fill(_):
        clear()
        mixture.value = _examples[example.value]
        if example.value.startswith("Ester "):
            steps.value = 3
        examples.value = expected.value = ""

    def table(rows):
        return _table(rows, list(rows[0])) if rows else ""

    def path_view(report):
        paths = report["paths"]
        header = (f"<b>{len(paths)} checked paths</b> · {report['states']} states · "
                  f"{len(report['rejected'])} rejected · stop: {report['stop_reason'] or 'within bounds'}")
        items = [w.HTML(header + "<br>" + escape(" ".join(report["limits"])) + table(report["rejected"]))]
        if not paths:
            return items
        columns = ["smiles", "moves", "centers"]
        if report["training_rows"]:
            columns.extend(["neighbors", "vote"])
            items.append(w.HTML("Ordered by local example votes for the first move, not product preference."))
        if report["expected"].strip():
            columns.append("key")
        items.append(w.HTML(_table(paths, columns)))
        choice = field(w.Dropdown, "Inspect path", options=[p["smiles"] for p in paths])
        detail = w.VBox()

        def inspect(_=None):
            path = paths[choice.index]
            records = []
            for s, check in zip(path["steps"], path["checks"]):
                records.append(w.HTML(f"<b>{escape(s['kind'])}</b> · {escape(s['before'])} → "
                                      f"{escape(s['after'])}" + table(s["transfers"]) + table([check])
                                      + "<details><summary>Atom maps (index + 1)</summary>"
                                      + escape(s["indexed_before"] + " → " + s["indexed_after"]) + "</details>"))
            detail.children = tuple(records)

        choice.observe(inspect, "value")
        inspect()
        return [*items, choice, detail]

    def pair(widget):
        if not widget.value.strip():
            return None
        values = list(map(float, widget.value.split()))
        if len(values) != 2:
            raise ValueError(f"{widget.description}: enter two numbers separated by a space.")
        return values

    def run(action):
        clear()
        try:
            if action is rank:
                data = dict(solvent=liquid.value, reagent=additive.value,
                            ligands=_rank_ligands(liquid.value, additive.value), scope=_SCOPE)
                items = [w.HTML("<b>Suzuki ligand comparison</b> · " + escape(_SCOPE)
                                + table(data["ligands"]))]
            elif action is calculate:
                a, b = pair(acid) or (None, None)
                data = _thermo(temp.value, acid=a, conjugate=b, products=pair(products),
                               barriers=pair(barriers), solvent=solvent.value)
                items = [w.HTML(f"<b>{data['kelvin']:g} K</b> · {escape(data['medium'])}<br>"
                                + table([data["transfer"]] if "transfer" in data else [])
                                + table(data["comparisons"]) + escape(data["note"]))]
            elif action is discover:
                data = _review_search(mixture.value.strip(), steps.value, states.value,
                                      examples.value, expected.value)
                items = path_view(data)
                if data["paths"]:
                    from ._discovery import _start
                    items.insert(1, w.Image(value=_drawing(_start(data["input"]), "Arrow indices", True)))
            else:
                mol = _parse(mixture.value, "mixture")
                if action is single:
                    data = _xtb(mol)
                    items = [w.HTML(f"{data['energy_Eh']} Eh · {escape(data['note'])}")]
                else:
                    data = _electronic_map(mol)
                    data["acid_base"] = _transfer_ranges(mol)
                    items = [w.Image(value=_drawing(mol, "Input atom indices", True)),
                             w.HTML(escape(data["note"]) + table(data["atoms"])
                                    + ("First 16 contributors." if data["limited"] else "")
                                    + table(data["forms"]) + ("Class pKa ranges, approximate only."
                                    if data["acid_base"] else "") + table(data["acid_base"]))]
        except (ValueError, RuntimeError, OverflowError) as exc:
            output.children = (w.HTML("<b>Check inputs:</b> " + escape(str(exc))),)
            return
        output.children = tuple(items)
        shared["result_callback"](data)

    load.on_click(fill)
    for action in (analyze, discover, calculate, single, rank):
        action.on_click(run)
    for widget in (mixture, steps, states, expected, examples, temp, solvent, acid, products, barriers,
                   liquid, additive):
        widget.observe(clear, "value")
    return w.VBox([
        w.HTML("<h3>Reaction reasoning</h3>Separate partners with a dot. Atom indices start at zero."),
        line(example, load), mixture, shared["structure_picker"](mixture), line(analyze, single),
        w.HTML("<b>Explore electron movement</b> · Include explicit donors and acceptors. "
               "Optional rows: mixture | first move | + or − (use ASCII -)."),
        line(steps, states), line(examples, expected), discover,
        w.HTML("<b>Separate energy exercise</b> · Use paired values in kJ/mol relative to the same reactants. "
               "Leave unknown pairs blank. Example values are independent of the drawing."),
        line(temp, solvent), acid, line(products, barriers), calculate,
        w.HTML("<b>Experimental Suzuki screen</b> · Independent of the drawing. "
               "More points means more training comparisons won. " + escape(_SCOPE)),
        line(liquid, additive), rank, output,
    ])
