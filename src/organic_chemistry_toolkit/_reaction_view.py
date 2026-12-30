"""Offline single-step prediction and electron-flow workspace."""

from html import escape

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .electron_flow import _donors, generate_mechanism
from ._stereo_analysis import _chiral_centers
from ._path_assessment import _product_label
from ._plots import _inline_plots
from ._practice_reactions import _reaction_library, _comparison
from .prediction import predict_reaction, reagent_reference
from ._reaction_sites import _site_guide
from ._reagent_interpreter import _LDA

_FACE_PROFILES = ("NaBH4", "NaBH4 (excess)", "LiAlH4", "LiAlH4 (first addition)", _LDA, "HBr", "HCl", "H2O/H+",
                  "acetylide then aqueous workup", "HCN", "Grignard", "RLi", "malonate anion addition",
                  "RCOCl then H3O+ (enamine)", "MeOH/H+", "EtOH/H+", "H2SO4/heat", "H3PO4/heat",
                  "mCPBA", "Jones", "PCC", "alkoxide or thiolate", "NaOMe", "NaOEt",
                  "NaOPr", "KOtBu", "NaOtBu", "NaOH")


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
    # A partial picker cannot establish a complete favored set.
    if not set(chosen).issubset(groups):
        chosen = []
    report["major_answer"] = chosen
    report["displayed_groups"] = chosen or groups
    if not groups:
        if report.get("status") == "no reaction":
            return "<h4>No reaction expected under the stated conditions</h4>"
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
    if preferred := report.get("preferred_elimination"):
        answer = "<br>".join("<code>" + escape(" + ".join(g)) + "</code>" for g in preferred)
        return (f"<h4>Preferred within elimination only</h4>{answer}"
                "<br>The overall major product is unresolved. Other pathways can compete.")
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
    typed = w.Text(description="Typed reagent", placeholder="Optional name, formula or free anion SMILES", **wide)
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
    solvent = w.Text(description="Solvent", placeholder="e.g. THF, 0.5 M, 2 h")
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
    player = w.VBox()
    arrows = w.Output()

    def clear_player():
        replay.layout.display = arrows.layout.display = ""
        if player.children:
            def dispose(widget):
                for child in getattr(widget, "children", ()):
                    dispose(child)
                widget.close()

            dispose(player.children[0])
            player.children = ()

    def reset(*_):
        clear_player()
        reference.children = ()
        results.layout.display = "none"
        selection.options = ()
        if replay.value:
            arrows.clear_output()
        message.value = replay.value = ""

    def configure(*_):
        profile = profiles.loc[reagent.value]
        general = reagent.value in _FACE_PROFILES and reagent.value not in {"NaBH4", "NaBH4 (excess)", "LiAlH4"}
        faces.description = "Compare stereochemistry" if typed.value.strip() or general else "Compare ketone faces"
        if typed.value.strip():
            partner_box.layout.display = faces.layout.display = ""
            hint.value = "Typed reagent overrides the list. Clear Partner if the reagent already specifies it."
            reset()
            return
        partner_box.layout.display = "" if profile.second else "none"
        faces.layout.display = "" if reagent.value in _FACE_PROFILES else "none"
        hint.value = f"<b>{escape(profile.role)}</b> · {escape(profile.limits)}"
        reset()

    def example(_):
        typed.value = ""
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
            second=_parse(partner.value, "partner") if (partner.value.strip() if typed.value.strip()
                                                       else profiles.loc[reagent.value].second) else None,
            reagent=typed.value.strip() or reagent.value,
            solvent=solvent.value.strip(),
            temperature=degrees,
            product_formula=formula.value,
            enumerate_faces=faces.value and (bool(typed.value.strip()) or reagent.value in _FACE_PROFILES),
        )

    def inspect(change):
        if change["new"] is None:
            return
        if replay.value and not mechanism.disabled:
            clear_player()
            arrows.clear_output()
            replay.value = ""
        path, smiles = change["new"]
        candidate = report["candidates"].iloc[path - 1]
        mol = _parse(smiles, "product")
        centers = _chiral_centers(mol)
        label = _product_label(candidate, report["minor_groups"])
        exchange = candidate.changes.get("alcohol_exchange")
        product.value = _drawing(mol, f"Path {path} · {label}", numbered=bool(centers) or exchange is not None)
        detail.value = (
            f"<b>Path {path} · {escape(candidate.template)}</b><br>"
            f"<b>Path assessment: {escape(candidate.assessment)}.</b> {escape(candidate.assessment_reason)}<br>"
            f"{escape(candidate.selectivity)}<br><b>Stereochemistry:</b> "
            f"{escape(candidate.stereo or 'No additional assignment.')}"
            f"<br><b>Checks:</b> {escape(candidate.verification)}"
        )
        if exchange is not None:
            names = ("substrate", "supplied alkoxide", "solvent")
            slot, oxygen = candidate.changes["active_oxygen"]
            sources = ", ".join(f"C[{i}] from {names[s]} C[{j}]"
                                for i, (s, j) in enumerate(candidate.changes["product_origins"])
                                if s and mol.GetAtomWithIdx(i).GetAtomicNum() == 6)
            detail.value += f"<br><b>Active oxygen:</b> {names[slot]} O[{oxygen}]. "
            detail.value += sources or "All alkene carbons come from the substrate."
        if guide := _site_guide(candidate):
            detail.value += "<br><b>Reactive sites (input indices):</b> " + escape(guide)
        if audit := report.get("audit"):
            check = audit["paths"][path - 1]
            delta = ", ".join(f"{atom} {n:+}" for atom, n in check["delta"].items())
            detail.value += ("<br><b>Product group minus drawn inputs:</b> "
                             + escape(delta or "no net change")
                             + ". Reagents, workup and omitted by-products can account for differences."
                              + f" Unspecified stereo sites: {check['unspecified']}.")
            if evidence := audit.get("independent"):
                record = evidence[path - 1]
                fields = ("atoms", "charge", "isotopes", "skeleton", "mechanism", "stereo", "compatibility")
                detail.value += ("<br><b>Independent endpoint review: " + escape(record["status"]) + "</b><br>"
                                 + escape("; ".join(f"{k}: {record[k]}" for k in fields))
                                 + "<br>" + escape(" ".join(record["notes"]))
                                 + " Electron movement is checked separately during arrow replay.")
        if geometry := report.get("audit", {}).get("geometry", {}).get(path):
            detail.value += "<br><b>3D approach:</b> " + escape(geometry["note"])
        if history := report.get("discovered_paths", {}).get(path):
            detail.value += ("<br><b>Checked polar path</b> · " + escape(history["moves"])
                             + "<details><summary>Full mixture and pair transfers</summary>"
                             + "Index 0 is the first atom of the H-expanded mixture. Map labels start at 1."
                             + "".join("<p>" + escape(step["indexed_before"] + " → " + step["indexed_after"])
                                       + "<br>" + escape("; ".join(f"{t['source']} → {t['target']}"
                                                                   for t in step["transfers"])) + "</p>"
                                       for step in history["steps"]) + "</details>")
        if stages := report["surface_paths"].get(path):
            detail.value += ("<br><b>Surface model · net H2 balance and product stereochemistry checked</b>"
                              "<ol>" + "".join(f"<li>{escape(stage)}</li>" for stage in stages) + "</ol>")
        if "net_inputs" in candidate.changes:
            balance = report["audit"]["independent"][path-1]["net_balance"]
            detail.value += (f"<br><b>Net reaction balance: {escape(balance)}</b>"
                             f"<br>Added: <code>{escape(candidate.changes['net_inputs'])}</code>"
                             "<br>Other fragments: <code>" +
                             escape(" + ".join(candidate.changes["coproducts"]) or "none") +
                             "</code><br>Net balance alone does not establish a mechanism.")
        if centers:
            labels = ", ".join(f"{mol.GetAtomWithIdx(i).GetSymbol()}[{i}]: {label if label != '?' else 'unspecified'}"
                               for i, label in centers)
            detail.value += ("<br><b>Product configurations:</b> " + escape(labels) +
                             ". Indices refer to the product drawing. A change of CIP label alone does not prove inversion.")
        if candidate.geometry_options:
            detail.value += "<br>Unranked geometries: " + escape(", ".join(candidate.geometry_options))
        if candidate.changes.get("steps"):
            detail.value += "<br><b>Ordered steps</b><ol>" + "".join(
                f"<li>{escape(step['template'])}: <code>{escape(step['product'])}</code>"
                + (f"<br>{escape(step['reason'])}<details><summary>Atom tracking and other products</summary>"
                   f"<code>{escape(step['mapped_before'])} → {escape(step['mapped_after'])}</code>"
                   f"<br>Other products: {escape(' + '.join(step['coproducts']))}</details>"
                   if "role_plan" in candidate.changes else "") + "</li>"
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
            if report.get("named_substrate"):
                second, args["substrate"] = args["substrate"], Chem.MolFromSmiles(report["named_substrate"])
            if second is None and report["resolved_partner"]:
                second = Chem.MolFromSmiles(report["resolved_partner"])
            if typed.value.strip():
                hint.value = f"Interpreted as <b>{escape(report['reagent'])}</b>."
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
            if context := report.get("context"):
                conditions = [context["solvent"] or "Solvent unspecified",
                              {True: "protic", False: "aprotic", None: "proticity unknown"}[context["protic"]]]
                if context["temperature_c"] is not None:
                    conditions.append(f"{context['temperature_c']} °C")
                elif program := context.get("temperature_program"):
                    from ._condition_stages import _program_text
                    conditions.append(_program_text(program))
                conditions.extend(context[k] for k in ("duration", "concentration") if context[k])
                summary.value += ("<details><summary>Conditions and evidence</summary>"
                                  + escape(" · ".join(conditions)) + "<br>Rule-based: "
                                  + escape(report["evidence"]["outcome"])
                                  + ". Formal checks do not establish experimental preference.</details>")
            parts = report["reactivity"].get("components", [])
            if any(p["role"] for p in parts):
                labels = [f"Stage {p['stage']} · {p['component']}: {p['role'] or 'role not assigned'}"
                          for p in parts]
                summary.value += ("<details><summary>Possible roles in the printed conditions</summary>"
                                  + "<br>".join(map(escape, labels)) + "</details>")
            if minors := report["minor_groups"]:
                summary.value += ("<b>Predicted minor:</b> "
                                  + " or ".join("<code>" + escape(" + ".join(g)) + "</code>" for g in minors)
                                  + ". No product ratio predicted.<br>")
            if comparisons := report.get("thermal_comparisons"):
                summary.value += "<br><b>Separate thermal possibilities · heating not specified</b>"
                for comparison in comparisons:
                    targets = " or ".join(" + ".join(group) for group in comparison["products"])
                    summary.value += (f"<br>{escape(comparison['template'])}: "
                                      f"<code>{escape(comparison['substrate'])} → {escape(targets)}</code>. "
                                      + escape(comparison["reason"]))
            for group in report.get("preferred_closure", []):
                summary.value += ("<br><b>Preferred within ring closure only:</b> <code>"
                                  + escape(" + ".join(group)) + "</code>")
            if plan := report.get("carbonyl_selectivity"):
                labels = [("Aldehydes", "aldehydes"), ("Ketones", "ketones"),
                          ("Esters", "esters"), ("Ester sites retained", "retained_esters"),
                          ("Acetal sites retained", "retained_acetals"),
                          ("Reduction sites" if plan["extent"] == "complete" else "Preferred initial sites",
                           "preferred_sites")]
                summary.value += "<br><b>Carbonyl comparison · input indices</b><br>" + "<br>".join(
                    title + ": " + ", ".join(f"C[{i}]" for i in plan[field])
                    for title, field in labels if plan.get(field))
            orbital = [f"Input {j}, atom {s['atom']} · {s['role']}: {s['reason']}"
                       for j, sites in enumerate(report["reactivity"]["orbitals"], 1) for s in sites]
            if orbital:
                summary.value += ("<details><summary>Orbital interactions to consider</summary>"
                                  + "<br>".join(map(escape, orbital)) + "</details>")
            if sites := report.get("audit", {}).get("sites"):
                summary.value += ("<details><summary>Inspect reactive sites before reaction</summary>"
                                  + "<br>".join(map(escape, sites)) + "</details>")
            for j, (sites, choices) in enumerate(zip(report["reactivity"].get("sites", []),
                                                     report["reactivity"].get("competition", [])), 1):
                if sites:
                    evidence = [f"Atom {s['atom']} · {s['role']} ({s['kind']}): {s['evidence']}" for s in sites]
                    summary.value += (f"<details><summary>Input {j} · site roles and possible competition</summary>"
                                      + "<br>".join(map(escape, [*choices, *evidence])) + "</details>")
            if relationships := report.get("audit", {}).get("stereo"):
                summary.value += "<br>" + "<br>".join(map(escape, relationships))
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
                    role = _product_label(candidate, report["minor_groups"])
                    label = f"{path} · {role} · {candidate.mechanism} · {composition} · {smiles}"
                    if "alcohol_exchange" in candidate.changes:
                        label += " · after exchange" if candidate.changes["alcohol_exchange"] else " · direct"
                    if candidate.assessment == "mechanistically unfavorable":
                        label = "Unfavorable · " + label
                    options.append((label, (path, smiles)))
            selection.options = options
            selection.index = 0
            if len(candidates) > 1 or any(len(group) > 1 for group in candidates.products):
                paths = "<ol>" + "".join(
                    f"<li>{escape(c.mechanism)} · {escape(_product_label(c, report['minor_groups']))} · "
                    f"<code>{escape(' + '.join(c.products))}</code>"
                    f"<br><b>{escape(c.assessment)}</b> · {escape(c.assessment_reason)}</li>"
                    for c in candidates.itertuples()
                ) + "</ol>"
                summary.value += ("<details><summary>Compare all paths</summary>" + paths + "</details>"
                                  if report.get("major_answer") else paths)
            from ._role_flow import _available
            mechanism.disabled = ((report["reagent"] not in _donors and not _available(report))
                                  or any("acid_epoxide" in changes and not changes.get("opening_replay")
                                         for changes in candidates.changes)
                                  or (report["reagent"] == "RLi"
                                      and "epoxide opening then ether closure" not in candidates.template.values))
            selected_steps.disabled = mechanism.disabled
            if mechanism.disabled:
                replay.value = "Arrow replay is unavailable for this reaction."
            results.layout.display = ""
        except Exception as exc:
            message.value = escape(str(exc))

    def show_steps(action):
        clear_player()
        arrows.clear_output()
        number = selection.value[0] if action is selected_steps else None
        with arrows, _inline_plots():
            try:
                flow = generate_mechanism(**inputs(), show=True, path_number=number)
            except Exception as exc:
                replay.value = f"Arrow replay unavailable: {escape(str(exc))}"
                return
        shared["result_callback"](flow)
        replay.value = f"<b>Arrow replay · {escape(flow['status'])}</b>" + _notes(flow)
        if not flow["steps"].empty:
            from ._mechanism_player import _player

            player.children = (_player(w, flow, selection.value[0], spoilers=(replay, arrows)),)
            replay.value += "<ol>" + "".join(
                f"<li>Path {step.path}, step {step.step}: {escape(step.action)}"
                f"<br><small>{escape(step.arrow_guide)} · Independent electron count: "
                f"{escape(step.independent_electrons)}</small></li>"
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
        typed.value = ""
        if not loading:
            practice.value = -1
        if data["reagent"] in profiles.index:
            reagent.value = data["reagent"]
        else:
            typed.value = data["reagent"]
        substrate.value = data["substrate"]
        partner.value = data.get("partner", "")
        temperature.value = data.get("temperature", "")
        solvent.value = data.get("solvent", "")
        formula.value = data.get("product formula", "")
        major.value = data.get("request", "").lower() == "major product"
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
        player, replay,
        arrows,
    ])
    selection.observe(inspect, "value")
    practice.observe(load_question, "value")
    reagent.observe(configure, "value")
    typed.observe(configure, "value")
    for field in (reagent, typed, substrate, partner, solvent, temperature, faces, formula, major):
        field.observe(edited, "value")
    configure()
    example(None)
    return w.VBox([
        w.HTML("<h3>Reactions &amp; mechanisms</h3>Enter SMILES or load the selected reagent’s example."),
        practice, prompt,
        row(reagent, button("Load example", example)),
        typed,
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
