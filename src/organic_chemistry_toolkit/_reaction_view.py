"""Offline single-step prediction and electron-flow workspace."""

from html import escape

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .electron_flow import _donors, generate_mechanism
from ._practice_reactions import _reaction_library, _comparison
from .prediction import predict_reaction, reagent_reference
from ._reaction_sites import _site_guide


def _parse(text, label):
    # Reject names locally instead of triggering molecule()'s PubChem fallback.
    params = Chem.SmilesParserParams()
    params.parseName = False
    with Chem.rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text.strip(), params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Enter valid {label} SMILES or choose a structure from the library.")
    return mol


def _drawing(mol, label, numbered=False):
    drawer = rdMolDraw2D.MolDraw2DCairo(300, 190)
    drawer.drawOptions().addAtomIndices = numbered
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, legend=label)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def _notes(report):
    return "<ul>" + "".join(f"<li>{escape(note)}</li>" for note in report["notes"]) + "</ul>"


def _answer_summary(report):
    """Describe what the picker shows without inferring selectivity from a lone candidate."""
    groups = list(dict.fromkeys(report["candidates"].products))
    chosen = list(dict.fromkeys(report["favored_groups"]))
    report["major_answer"] = chosen
    report["displayed_groups"] = chosen or groups
    if not groups:
        return "<h4>No supported answer</h4>Check the substrate and conditions."
    if chosen:
        answer = "<br>".join("<code>" + escape(" + ".join(g)) + "</code>" for g in chosen)
        other = len(set(groups) - set(chosen))
        message = f"<h4>Favored product groups</h4>{answer}"
        if other:
            message += (f"<br>Other product groups: {other}. Clear Major product requested "
                        "and predict again to inspect alternatives.")
        return message
    if report["status"] == "incomplete":
        return "<h4>Major product unresolved</h4>Only a partial candidate list is available."
    if len(groups) == 1:
        return ("<h4>One candidate group</h4>The model has no second group to compare. "
                "This does not establish that the reaction gives only this product.")
    skeletons = {tuple(sorted(Chem.CanonSmiles(s, useChiral=False) for s in group)) for group in groups}
    if len(skeletons) == 1:
        return (f"<h4>Major product unresolved</h4>Same connectivity, {len(groups)} stereochemical "
                "possibilities. Compare the drawings; no isomer is preferred.")
    return ("<h4>Major product unresolved</h4>Competing products have different connectivity. "
            "Compare the reacting sites and conditions before choosing.")


def _reaction_view(w, shared, use_structure, send_to):
    """Build a per-dashboard reaction editor; no prediction runs on a field edit."""
    profiles = reagent_reference().set_index("reagent")
    questions = _reaction_library()
    wide = dict(style={"description_width": "initial"}, layout={"width": "98%"})

    def row(*children):
        return w.HBox(children, layout={"flex_flow": "row wrap", "align_items": "center"})

    def button(label, action):
        item = w.Button(description=label, layout={"width": "auto"})
        item.on_click(action)
        return item

    profiles.loc["KCN"] = profiles.loc["NaCN"]
    reagent = w.Dropdown(description="Reagent", options=sorted(profiles.index), value="NaOEt")
    practice = w.Dropdown(description="Practice question", **wide,
                          options=[("Custom reaction", -1)] + [
                              (f"{q.source} · {q.prompt}", i) for i, q in enumerate(questions)])
    prompt = w.VBox()
    reference = w.VBox()
    loading = False
    substrate = w.Text(description="Substrate", **wide)
    partner = w.Text(description="Partner", **wide)
    picker = shared["structure_picker"]
    substrate_picker = picker(substrate)
    partner_box = w.VBox([partner, picker(partner)])
    solvent = w.Text(description="Solvent", placeholder="Optional reaction medium")
    temperature = w.Text(description="Temp (°C)", placeholder="Optional, e.g. -78")
    formula = w.Text(description="Product formula", placeholder="Optional neutral formula, e.g. C5H9BrO", **wide)
    faces = w.Checkbox(description="Compare ketone faces", indent=False)
    major = w.Checkbox(description="Major product requested", indent=False)
    hint = w.HTML()
    message = w.HTML()
    summary = w.HTML()
    selection = w.Dropdown(description="Product", **wide)
    detail = w.HTML()
    start, other, product = (w.Image(format="png") for _ in range(3))
    replay = w.HTML()
    arrows = w.Output()

    def reset(*_):
        reference.children = ()
        results.layout.display = "none"
        selection.options = ()
        if replay.value:
            arrows.clear_output()
        message.value = replay.value = ""

    def configure(*_):
        profile = profiles.loc[reagent.value]
        partner_box.layout.display = "" if profile.second else "none"
        faces.layout.display = "" if reagent.value in ("NaBH4", "LiAlH4") else "none"
        hint.value = f"<b>{escape(profile.role)}</b> · {escape(profile.limits)}"
        reset()

    def example(_):
        practice.value = -1
        profile = profiles.loc[reagent.value]
        substrate.value = profile.substrate
        partner.value = profile.second or ""
        solvent.value = temperature.value = formula.value = ""
        major.value = False
        faces.value = False
        reset()

    def inputs():
        try:
            degrees = float(temperature.value) if temperature.value.strip() else None
        except ValueError:
            raise ValueError("Use a number for temperature in °C, or leave it blank.") from None
        return dict(
            substrate=_parse(substrate.value, "substrate"),
            second=_parse(partner.value, "partner") if profiles.loc[reagent.value].second else None,
            reagent=reagent.value,
            solvent=solvent.value.strip(),
            temperature=degrees,
            product_formula=formula.value,
            enumerate_faces=faces.value and reagent.value in ("NaBH4", "LiAlH4"),
        )

    def inspect(change):
        if change["new"] is None:
            return
        if replay.value and not mechanism.disabled:
            arrows.clear_output()
            replay.value = ""
        path, smiles = change["new"]
        candidate = report["candidates"].iloc[path - 1]
        mol = _parse(smiles, "product")
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        product.value = _drawing(mol, f"Path {path} · {candidate['rank']}", numbered=bool(centers))
        detail.value = (
            f"<b>Path {path} · {escape(candidate.template)}</b><br>"
            f"<b>Path assessment: {escape(candidate.assessment)}.</b> {escape(candidate.assessment_reason)}<br>"
            f"{escape(candidate.selectivity)}<br><b>Stereochemistry:</b> "
            f"{escape(candidate.stereo or 'No additional assignment.')}"
            f"<br><b>Checks:</b> {escape(candidate.verification)}"
        )
        if guide := _site_guide(candidate):
            detail.value += "<br><b>Reactive sites (input indices):</b> " + escape(guide)
        if stages := report["surface_paths"].get(path):
            detail.value += ("<br><b>Surface model · net H2 balance and product stereochemistry checked</b>"
                             "<ol>" + "".join(f"<li>{escape(stage)}</li>" for stage in stages) + "</ol>")
        if centers:
            labels = ", ".join(f"{mol.GetAtomWithIdx(i).GetSymbol()}[{i}]: {label if label != '?' else 'unspecified'}"
                               for i, label in centers)
            detail.value += ("<br><b>Product configurations:</b> " + escape(labels) +
                             ". Indices refer to the product drawing. A change of CIP label alone does not prove inversion.")
        if candidate.geometry_options:
            detail.value += "<br>Unranked geometries: " + escape(", ".join(candidate.geometry_options))
        if candidate.changes.get("steps"):
            detail.value += "<br><b>Ordered steps</b><ol>" + "".join(
                f"<li>{escape(step['template'])}: <code>{escape(step['product'])}</code></li>"
                for step in candidate.changes["steps"]
            ) + "</ol>"
        message.value = ""

    report = None

    def predict(_):
        nonlocal report
        reset()
        try:
            args = inputs()
            second = args["second"]
            report = predict_reaction(**args)
            answer = _answer_summary(report) if major.value else ""
            if practice.value >= 0:
                question = questions[practice.value]
                reference.children = (
                    w.HTML(f"<b>Reference · {escape(question.source)}</b><br>"
                           f"{_comparison(question, report)} {escape(question.explanation)}"),
                    row(*(w.Image(value=_drawing(_parse(s, "answer"), f"Reference {i}"), format="png")
                          for i, s in enumerate(question.answers, 1))),
                )
            shared["result_callback"](report)
            candidates = report["candidates"]
            unfavorable = candidates[candidates.assessment == "mechanistically unfavorable"]
            summary.value = (
                f"<h4>Competition · {escape(report['status'])}</h4>"
                f"{escape(report['reasoning'])}{_notes(report)}"
            )
            summary.value = answer + summary.value
            if not unfavorable.empty:
                summary.value += ("<b>Mechanistically unfavorable paths:</b> "
                                  + ", ".join(str(i+1) for i in unfavorable.index)
                                  + ". Retained for comparison, not established minor products.<br>")
            if report["excluded"]:
                summary.value += "<b>Excluded paths</b><ul>" + "".join(
                    f"<li>{escape(item['template'])}: {escape(item['reason'])}</li>"
                    for item in report["excluded"]
                ) + "</ul>"
            if candidates.empty:
                message.value = summary.value
                return
            start.value = _drawing(args["substrate"], "Substrate · atom indices", True)
            other.layout.display = "none" if second is None else ""
            if second is not None:
                other.value = _drawing(second, "Partner · atom indices", True)
            options = []
            for path, candidate in enumerate(candidates.itertuples(), 1):
                if report.get("major_answer") and candidate.rank != "favored":
                    continue
                for smiles, composition in zip(candidate.products, candidate.formula):
                    label = f"{path} · {candidate.rank} · {candidate.mechanism} · {composition} · {smiles}"
                    if candidate.assessment == "mechanistically unfavorable":
                        label = "Unfavorable · " + label
                    options.append((label, (path, smiles)))
            selection.options = options
            selection.index = 0
            if len(candidates) > 1 or any(len(group) > 1 for group in candidates.products):
                paths = "<ol>" + "".join(
                    f"<li>{escape(c.mechanism)} · {escape(c.rank)} · "
                    f"<code>{escape(' + '.join(c.products))}</code>"
                    f"<br><b>{escape(c.assessment)}</b> · {escape(c.assessment_reason)}</li>"
                    for c in candidates.itertuples()
                ) + "</ol>"
                summary.value += ("<details><summary>Compare all paths</summary>" + paths + "</details>"
                                  if report.get("major_answer") else paths)
            mechanism.disabled = (report["reagent"] not in _donors
                                  or "complete ester saponification" in candidates.template.values)
            selected_steps.disabled = mechanism.disabled
            if mechanism.disabled:
                replay.value = "Arrow replay is unavailable for this reaction."
            results.layout.display = ""
        except Exception as exc:
            message.value = escape(str(exc))

    def show_steps(action):
        arrows.clear_output()
        number = selection.value[0] if action is selected_steps else None
        with arrows:
            try:
                flow = generate_mechanism(**inputs(), show=True, path_number=number)
            except Exception as exc:
                replay.value = f"Arrow replay unavailable: {escape(str(exc))}"
                return
        shared["result_callback"](flow)
        replay.value = f"<b>Arrow replay · {escape(flow['status'])}</b>" + _notes(flow)
        if not flow["steps"].empty:
            replay.value += "<ol>" + "".join(
                f"<li>Path {step.path}, step {step.step}: {escape(step.action)}"
                f"<br><small>{escape(step.arrow_guide)}</small></li>"
                for step in flow["steps"].itertuples()
            ) + "</ol>"

    def reuse(item):
        if selection.value is None:
            return
        _, smiles = selection.value
        try:
            if item is next_step:
                substrate.value = smiles
                partner.value = solvent.value = temperature.value = formula.value = ""
                major.value = False
                reset()
                message.value = "Product loaded as substrate. Choose the next reagent and conditions."
            elif item is save:
                use_structure(smiles)
                message.value = "Product saved to the structure library."
            else:
                send_to(smiles, item.description)
        except Exception as exc:
            message.value = escape(str(exc))

    def open_reaction(data):
        if not loading:
            practice.value = -1
        reagent.value = data["reagent"]
        substrate.value = data["substrate"]
        partner.value = data.get("partner", "")
        temperature.value = data.get("temperature", "")
        solvent.value = data.get("solvent", "")
        formula.value = data.get("product formula", "")
        major.value = "request" in data
        faces.value = False
        reset()

    def load_question(change):
        nonlocal loading
        prompt.children = reference.children = ()
        if change["new"] < 0:
            return
        question = questions[change["new"]]
        loading = True
        try:
            data = dict(reagent=question.reagent, substrate=question.substrate,
                        solvent=question.solvent, partner=question.partner)
            if question.major:
                data["request"] = "major product"
            open_reaction(data)
            prompt.children = (
                w.HTML(f"<b>{escape(question.prompt)}</b> Try it first, then click Predict reaction. "
                       "Editing an input switches to Custom reaction."),
                row(*(w.Image(value=_drawing(_parse(s, label), label), format="png")
                      for s, label in ((question.substrate, "Substrate"), (question.partner, "Partner")) if s)),
            )
        finally:
            loading = False

    def edited(change):
        if not loading:
            practice.value = -1
        reset()

    shared["open_reaction"] = open_reaction
    def run_question(question):
        practice.value = -1
        practice.value = questions.index(question)
        predict(None)

    shared["run_question"] = run_question
    run = button("Predict reaction", predict)
    run.button_style = "primary"
    next_step = button("Use as substrate", reuse)
    save = button("Save to library", reuse)
    mechanism = button("Show mechanisms", show_steps)
    selected_steps = button("Explain selected path", show_steps)
    destinations = [button(name, reuse) for name in ("Spectroscopy", "Workspace", "3D")]
    results = w.VBox([
        summary,
        w.HTML("Compare paths in the product list. Ranks are qualitative; unranked order has no meaning."),
        selection,
        row(start, other, product),
        detail,
        row(next_step, save, *destinations),
        row(selected_steps, mechanism, w.HTML("Show mechanisms replays all supported paths.")),
        replay,
        arrows,
    ])
    selection.observe(inspect, "value")
    practice.observe(load_question, "value")
    reagent.observe(configure, "value")
    for field in (reagent, substrate, partner, solvent, temperature, faces, formula, major):
        field.observe(edited, "value")
    configure()
    example(None)
    return w.VBox([
        w.HTML("<h3>Reactions &amp; mechanisms</h3>Enter SMILES or load the selected reagent’s example."),
        practice, prompt,
        row(reagent, button("Load example", example)),
        hint,
        substrate,
        substrate_picker,
        partner_box,
        row(solvent, temperature, faces),
        row(formula, major),
        run,
        message,
        reference,
        results,
    ])
