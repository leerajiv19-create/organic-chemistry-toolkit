"""Editable offline sequence workspace."""

from html import escape

from rdkit import Chem

from ._reaction_view import _drawing
from ._sequence_engine import _EXAMPLES, _EXPLICIT, _ISOLATE, _NET_GRIGNARD, _simulate_sequence
from .prediction import reagent_reference


def _sequence_view(w, shared, field, button, line):
    profiles = reagent_reference().set_index("reagent")
    options = [*_EXPLICIT, _NET_GRIGNARD, _ISOLATE, *sorted(set(profiles.index) - {"Grignard"})]
    start = field(w.Text, "Starting SMILES")
    example = field(w.Dropdown, "Sequence example", options=list(_EXAMPLES))
    limit = field(w.BoundedIntText, "Branch limit", min=1, max=32, value=12)
    editor, output = w.VBox(), w.VBox()
    message = w.HTML()
    rows = []

    def action(label, icon, fn, primary=False):
        control = button(label, icon, primary)
        control.on_click(fn)
        return control

    def clear(_=None):
        if output.children:
            shared["result_callback"](None)
        output.children = ()
        message.value = ""

    def rebuild():
        clear()
        editor.children = tuple(box for _, box in rows)
        for i, (_, box) in enumerate(rows, 1):
            box.children[0].children[0].value = f"<b>Step {i}</b>"
        add.disabled = len(rows) >= 12

    def append(data):
        controls = {
            "reagent": field(w.Combobox, "Reagent", options=options, value=data["reagent"],
                             ensure_option=False, continuous_update=False),
            "partner": field(w.Text, "Partner SMILES", value=data.get("partner", "")),
            "solvent": field(w.Text, "Solvent", value=data.get("solvent", "")),
            "temperature": field(w.Text, "Temperature (°C)", value=str(data.get("temperature", ""))),
            "equivalents": field(w.Text, "Equivalents", value=str(data.get("equivalents", ""))),
        }
        hint = w.HTML()
        partner = w.VBox([controls["partner"], shared["structure_picker"](controls["partner"])])

        def refresh(change=None):
            key = controls["reagent"].value
            net = "Grignard" if key == _NET_GRIGNARD else key
            isolation = key == _ISOLATE
            needs = net in profiles.index and bool(profiles.loc[net, "second"])
            if change and (change["old"] == _ISOLATE or isolation):
                controls["partner"].value = ""
            controls["partner"].description = "Isolate SMILES" if isolation else "Partner SMILES"
            for name in ("solvent", "temperature"):
                if isolation:
                    controls[name].value = ""
                controls[name].layout.display = "none" if isolation else ""
            if not needs and not isolation:
                controls["partner"].value = ""
            partner.layout.display = "" if needs or isolation else "none"
            explicit = key in _EXPLICIT
            eq = controls["equivalents"]
            if not explicit:
                eq.value = ""
            eq.layout.display = "" if explicit else "none"
            if isolation:
                text = "Copy one neutral organic product from the preceding step, including its stereochemistry."
            elif explicit:
                text = ("Aqueous protonation of the tracked alkoxide." if key == "H3O+" else
                        "Dry ether or THF. Simple aldehyde or ketone → alkoxide; add H3O+ separately.")
            elif net in profiles.index:
                text = "Net profile · " + profiles.loc[net, "limits"]
            else:
                text = "Typed conditions · Use ‘then’ for separate stages. Include each donor in the text."
            if needs:
                text += " Partner example: " + profiles.loc[net, "second"]
            hint.value = escape(text)

        def change(delta):
            i = editor.children.index(box)
            if delta == 0:
                rows.pop(i)
            elif 0 <= i + delta < len(rows):
                rows.insert(i + delta, rows.pop(i))
            rebuild()

        box = w.VBox([
            line(w.HTML(), controls["reagent"], action("Up", "arrow-up", lambda _: change(-1)),
                 action("Down", "arrow-down", lambda _: change(1)),
                 action("Remove", "minus", lambda _: change(0))),
            hint, partner, line(controls["solvent"], controls["temperature"], controls["equivalents"]),
        ])
        rows.append((controls, box))
        for widget in controls.values():
            widget.observe(clear, "value")
        controls["reagent"].observe(refresh, "value")
        refresh()
        rebuild()

    def load(_=None):
        substrate, steps = _EXAMPLES[example.value]
        start.value = substrate
        rows.clear()
        for step in steps:
            append(step)

    def structure(smiles, label):
        image = w.Image(format="png", value=_drawing(Chem.MolFromSmiles(smiles), label, True))
        image.layout = w.Layout(width="300px", max_width="100%", height="auto")
        send = action("Open in Workspace", "pencil", lambda _: shared["send_to"](smiles, "Workspace"))
        restart = action("Use as start", "repeat", lambda _: setattr(start, "value", smiles))
        return w.VBox([image, w.HTML(f"<code>{escape(smiles)}</code>"), line(send, restart)])

    def run(_):
        clear()
        try:
            steps = [{k: control.value for k, control in row.items()} for row, _ in rows]
            report = _simulate_sequence(start.value, steps, max_branches=limit.value)
        except ValueError as exc:
            message.value = escape(str(exc))
            return
        branches = report["branches"]
        choice = field(w.Dropdown, "Inspect branch", options=[
            (f"{i+1} · {path['status']} · " + " + ".join(path.get("products", [])), i)
            for i, path in enumerate(branches)])
        body = w.VBox()

        def inspect(_=None):
            path = branches[choice.value]
            cards = [structure(report["start"], "Start")]
            for event in path["history"]:
                conditions = event["conditions"]
                title = f"Step {event['index']} · {conditions['reagent']} · {event['kind']}"
                detail = [event.get("template", ""), event.get("mechanism", ""), event.get("stereo", ""),
                          event.get("prediction_status", ""), "favored in this step" if event["favored"] else ""]
                notes = [event["reasoning"], *event["notes"]]
                if event["kind"] == "net":
                    if event["assessment"] != "not assessed":
                        notes.append(f"{event['assessment']}: {event['assessment_reason']}")
                elif "required_equivalents" in event:
                    notes.append(f"Required for this step: {event['required_equivalents']:g} eq.")
                cards.append(w.HTML(f"<h4>{escape(title)}</h4>" +
                                    escape(" · ".join(filter(None, detail))) + "<br>" +
                                    "<br>".join(map(escape, notes))))
                if "role_plan" in event.get("changes", {}):
                    for stage in event["changes"]["steps"][:-1]:
                        cards.append(structure(stage["product"], stage["template"]))
                if conditions["partner"] and event["kind"] != "isolation":
                    cards.append(structure(conditions["partner"], "Partner"))
                cards.append(line(*(structure(p, f"{formula} | charge {charge:+d}")
                                    for p, formula, charge in zip(event["products"], event["formulas"],
                                                                  event["charges"]))))
            if path["status"] == "stopped":
                cards.append(w.HTML(f"<b>Stopped at step {path['failed_step']}</b>: " + escape(path["reason"])))
            body.children = tuple(cards)

        choice.observe(inspect, "value")
        inspect()
        message.value = f"{len(branches)} branch(es)."
        if report["truncated"]:
            message.value += f" Branch limit reached; {report['omitted_candidates']} candidate(s) omitted."
        output.children = (choice, body)
        shared["result_callback"](report)

    add = action("Add step", "plus", lambda _: append({"reagent": "PCC"}))
    start.observe(clear, "value")
    limit.observe(clear, "value")
    load()
    return w.VBox([
        w.HTML("<h3>Reaction sequence simulator</h3>Follow isolated products between net profiles. "
               "Only explicit addition and workup track the charged intermediate. Conditions are used "
               "where supported; branch order is not a yield or preference."),
        line(example, action("Load sequence", "refresh", load)), start, shared["structure_picker"](start),
        editor, line(add, limit, action("Run sequence", "play", run, True)), message, output,
    ])
