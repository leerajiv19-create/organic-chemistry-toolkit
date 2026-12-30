"""Offline notebook explorer for plan_retrosynthesis results."""

from functools import lru_cache
from html import escape

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .mechanisms import mechanism_library
from . import _enol_ether
from .planning import reaction_outcomes


@lru_cache(maxsize=128)
def _drawing(smiles, numbered=False):
    mol = Chem.MolFromSmiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DSVG(240, 126)
    drawer.drawOptions().addAtomIndices = numbered
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    return svg[svg.index("<svg"):].replace(
        "<svg", '<svg style="max-width:100%;height:auto" role="img" '
        f'aria-label="{escape(smiles)}"', 1
    )


def _molecule(smiles, label, numbered=False):
    return (
        '<div style="flex:1 1 150px;min-width:0;text-align:center">'
        f'<b>{escape(label)}</b><br>{_drawing(smiles, numbered)}<br>'
        f'<code style="white-space:normal">{escape(smiles)}</code></div>'
    )


def _tree(route, steps, selected):
    """Follow actual parent edges; don't expand a shared intermediate twice."""
    seen = set()

    def branch(number):
        step = steps[number]
        if number in seen:
            return f"↑ Shared product of step {number}"
        seen.add(number)
        parents = {steps[i]["product"]: i for i in step["depends_on"]}
        inputs = []
        for smiles in step["inputs"]:
            if smiles in parents:
                child = branch(parents[smiles])
            else:
                label = "Missing" if smiles in route["missing"] else "In stock"
                child = _molecule(smiles, label)
            inputs.append(
                '<div style="border-left:2px solid #8396aa;padding-left:8px;'
                f'flex:1 1 165px;min-width:0">↑ {child}</div>'
            )
        label = f"Step {number} · {step['reaction']}"
        if step["check"] != "exact_match":
            label += " · " + step["stereo_scope"]
        border = "3px solid #16867d" if selected == number else "1px solid #8396aa"
        return (
            f'<div style="border:{border};border-radius:8px;padding:4px">'
            + _molecule(step["forward_product"], label)
            + '</div><div style="display:flex;flex-wrap:wrap;gap:6px">'
            + "".join(inputs) + "</div>"
        )

    return branch(max(steps))


def _bond_changes(step):
    # The planner stores only formed/changed sites. Recover broken bonds and
    # orders from the exact forward outcome, never a connectivity-only match.
    first, *second = step["inputs"]
    if step["reaction"] in _enol_ether._MODES and len(step["inputs"]) == 3:
        second = second[:1]
    report = reaction_outcomes(first, step["reaction"], *second, explain=True)
    for row in report["ranked_outcomes"]:
        if step["forward_product"] not in row["products"]:
            continue
        changes = row["why"]["changes"]
        edits = []
        for kind in ("formed", "broken", "changed"):
            for edit in changes.get(kind + "_bonds", ()):
                pair = " – ".join(edit["atoms"])
                edits.append(f"{kind}: {pair} ({edit['before'] or 'none'} → {edit['after'] or 'none'})")
        if edits:
            return "; ".join(edits)
        break
    return "; ".join(" – ".join(pair) for pair in step["bond_sites"]) or "Not mapped"


def _sources(step):
    lines = []
    for index, ref in sorted(step["carbon_origins"].items()):
        source = "template supplied" if ref is None else f"input {ref[0]+1} atom {ref[1]}"
        origin = step["route_origins"].get(index)
        if origin:
            kind, start, atom = origin
            source += f" ({kind} {start}, atom {atom})"
        if step.get("portion_batches"):
            entries = [str(trace[index][0]+1) for _, trace in step["portion_batches"] if index in trace]
            if entries:
                source += " · stock entry " + " / ".join(entries)
        elif isinstance(step.get("carbon_portions"), dict):
            source += f" · stock entry {step['carbon_portions'][index][0] + 1}"
        lines.append(f"C[{index}] ← {source}")
    return "; ".join(lines) or "Not mapped"


def _grignard_guide(product):
    """Describe the selected alcohol without implying an atom-mapped replay."""
    guide = ("Grignard addition (schematic example): The C–Mg bond supplies the electron pair "
             "for a new C–C bond at the carbonyl carbon. The C=O π electrons move to "
             "oxygen. Acidic workup protonates the alkoxide.")
    mol = Chem.MolFromSmiles(product) if product else None
    if mol is None:
        return guide
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[C;X4]-[O;H1;+0]"))
    if len(sites) == 1:
        carbon = mol.GetAtomWithIdx(sites[0][0])
        degree = sum(atom.GetAtomicNum() == 6 for atom in carbon.GetNeighbors())
        if degree in (1, 2, 3):
            kind = ("primary", "secondary", "tertiary")[degree - 1]
            guide += f" The product is a {kind} alcohol."
    return guide


def _guidance(reaction, product=None):
    from ._carboxylate449 import _STEPS

    if reaction == _enol_ether._NAME:
        return ("Alkoxide removes an alpha hydrogen. The enolate forms C=C while the carbonyl "
                "oxygen bonds to the alkyl carbon and the halide leaves. Carbon attack competes.")
    if reaction == _enol_ether._CARBON:
        return ("Base removes an alpha hydrogen. The enolate carbon attacks the alkyl carbon "
                "while the leaving group departs. Oxygen attack can compete.")
    if reaction in _STEPS:
        return ("Carboxylate SN2: base removes the acid proton. A carboxylate oxygen attacks "
                "the primary alkyl carbon from the back as the carbon–halogen bond breaks "
                "to halide. The new O–C bond forms the ester.")
    if reaction == "Grignard epoxide opening":
        return ("The C–Mg bond supplies the electron pair for backside attack at an epoxide "
                "carbon, usually the less hindered one. Its C–O bond breaks toward oxygen. "
                "Protonate the resulting alkoxide only after ring opening.")
    if reaction == "ester Grignard acyl substitution":
        return ("The first C–Mg pair attacks the ester carbonyl. The tetrahedral alkoxide "
                "reforms C=O and expels alkoxide. The transient ketone reacts with a second "
                "equivalent of the same RMgX before workup.")
    if reaction == "Grignard addition":
        return _grignard_guide(product)
    if reaction in ("alkene bromomethoxylation", "alkene chloromethoxylation"):
        return ("Bridge the double bond with a halonium ion → methanol opens it from the opposite "
                "face → deprotonate. The methoxy carbon comes from solvent. Check both alkene geometries.")
    family = {
        "halide to nitrile": "SN2", "halide to alcohol": "SN2",
        "dehydrohalogenation": "E2", "esterification": "Fischer esterification",
        "NaBH4 aldehyde reduction": "carbonyl reduction",
        "NaBH4 ketone reduction": "carbonyl reduction",
    }.get(reaction, reaction)
    if family in mechanism_library:
        titles = " → ".join(frame["title"] for frame in mechanism_library[family])
        return f"{family} (schematic example): {titles}"
    return "No matching schematic. Use the bond changes to identify the reacting sites."


def _details(step):
    pictures = [_molecule(s, f"Input {i}", True) for i, s in enumerate(step["inputs"], 1)]
    pictures.append(_molecule(step["forward_product"], "Forward product", True))
    if step["product"] != step["forward_product"]:
        pictures.append(_molecule(step["product"], "Required structure"))
    fields = [
        ("Reagents / conditions", step["conditions"]),
        ("Rationale", " ".join(filter(None, (step["rationale"], step["site_reason"])))),
        ("Mechanism guide", _guidance(step["reaction"], step["forward_product"])),
        ("Stereo", f"{step['check'].replace('_', ' ')} · {step['stereo_scope']}. {step['stereo']}"),
        ("Selectivity", step["selectivity"]),
        ("Protection & cautions", " ".join(step["cautions"]) or "None flagged by this model."),
        ("Changed bonds (template edits)", _bond_changes(step)),
        ("Carbon sources (zero-based atom indices)", _sources(step)),
    ]
    if step["reaction"] == _enol_ether._NAME:
        fields.append(("Ether oxygen histories", "; ".join(
            f"O[{i}] ← input 1 atom {j}" for i,j in step["ether_oxygen_origins"])))
        if isinstance(step.get("ether_oxygen_stock"), tuple):
            fields.append(("Original stock oxygen", "; ".join(
                f"O[{i}] ← stock entry {slot+1} atom {j}" for i,slot,j in step["ether_oxygen_stock"])))
    if isinstance(step.get("stock_slots"), tuple):
        fields.append(("Input portions", ", ".join(
            "prepared ketone" if slot is None else f"stock entry {slot+1}" for slot in step["stock_slots"])))
    elif isinstance(step.get("input_portions"), tuple):
        fields.append(("Input portions", ", ".join(
            "intermediate" if slot is None else f"stock entry {slot+1}" for slot in step["input_portions"])))
        for number, (slots, _) in enumerate(step.get("portion_batches", ())[1:], 2):
            fields.append((f"Prepare portion {number}", ", ".join(
                "intermediate" if i is None else f"stock entry {i+1}" for i in slots)))
    if isinstance(step.get("mapped_edits"), dict):
        edit = step["mapped_edits"]
        fields.append(("Changed product atoms (zero-based)", ", ".join(map(str, edit["product_sites"]))
                       or "No mapped heavy-atom change"))
    if step["new_cc_bonds"]:
        fields.append(("New mapped C–C bonds", ", ".join(f"{a}–{b}" for a, b in step["new_cc_bonds"])))
    if variants := step.get("target_stereoisomers"):
        fields.append(("Compatible final stereoisomers",
                       "These add detail to the requested target. Select a structure to inspect it: "
                       + "; ".join(variants)))
    groups = [" + ".join(group) for group in step["other_products"]]
    if review := step.get("competition"):
        fields.append(("Template replay", f"{review['status']} · {review['preference']}. {review['evidence']}"))
        if review.get("condition_review", "not evaluated") != "not evaluated":
            options = "; ".join(" + ".join(group) for group in review["condition_alternatives"])
            fields.append(("Condition replay", review["condition_review"] +
                           (". Competing sets: " + options if options else "")))
        if review.get("site_competition"):
            fields.append(("Structural alternatives to consider", " ".join(review["site_competition"])))
        if review["coproducts"]:
            fields.append(("Formed alongside the product", " + ".join(review["coproducts"])))
        groups = [f"{label}: {' + '.join(group)}" for label, group in
                  zip(review["alternative_labels"], review["alternative_sets"])]
    if "profile_alternatives" in step:
        fields.append(("Reagent alternatives", "; ".join(" + ".join(group)
                       for group in step["profile_alternatives"]) or "None returned"))
    fields.append(("Competing products", f"{step['alternatives']} modeled alternative set(s). "
                   + ("Other template sets: " + "; ".join(groups) if groups else "")))
    return (
        '<div style="display:flex;flex-wrap:wrap;gap:6px">' + "".join(pictures) + "</div>"
        + "".join(f"<p><b>{label}</b> · {escape(value)}</p>" for label, value in fields)
    )


def _panels(frames):
    from base64 import b64encode
    from ._answer_key import _arrow_panel

    html = []
    for frame in frames.itertuples():
        png = b64encode(_arrow_panel(frame)).decode("ascii")
        html.append(f"<p>{escape(frame.action)}<br>{escape(frame.arrow_guide)}</p>"
                    f'<img alt="Electron flow" style="max-width:100%" src="data:image/png;base64,{png}">')
    return "".join(html)


def _replay(step):
    from ._route_reagents import _inputs, _matches, _profiles
    from .electron_flow import _donors, generate_mechanism
    from .templates import reaction_conditions

    unavailable = "No arrow replay matched this exact template and forward product. See the mechanism guide."
    profile = step.get("reagent_profile") or step["conditions"].split(" · ")[0]
    reaction = step["reaction"]
    if reaction == _enol_ether._NAME or (reaction == _enol_ether._CARBON and
            (len(step["inputs"]) == 3 or step.get("settings", {}).get("alkoxide"))):
        import pandas as pd
        from .electron_flow import _point
        from ._route_playback import _playback

        mode = _enol_ether._MODES[reaction]
        if (step.get("check", "exact_match") != "exact_match"
                or step.get("product", step["forward_product"]) != step["forward_product"]):
            return unavailable
        if salt := step.get("settings", {}).get("alkoxide"):
            from .route_planner import _step
            if (len(step["inputs"]) != 2 or step["conditions"] != reaction
                    or set(step["settings"]) != {"alkoxide"}):
                return unavailable
            net = _step(step["inputs"], reaction, step["forward_product"], "Ordered capture")
            if not net or net["check"] != "exact_match" or net["inputs"] != step["inputs"]:
                return unavailable
            molecules = tuple(map(Chem.MolFromSmiles, step["inputs"]))
            step = _enol_ether._ordered(net, salt, tuple(_enol_ether._replay(*molecules, salt)))
            if not step:
                return unavailable
        paths = _enol_ether._checked(step)
        frames = [dict(path=i, step=j, mechanism=reaction, action=f["title"],
                       mode=mode, alpha=p["alpha"], site=p["site"],
                       mapped_before=f["before"], mapped_after=f["after"], transfers=f["arrows"],
                       drawing_arrows=f["drawing"], electrons_per_arrow=2,
                       arrow_guide="; ".join(f"{_point(a)} → {_point(b)}" for a,b in f["arrows"]))
                  for i,p in enumerate(paths,1) if p["mode"]==mode and p["product"]==step["forward_product"]
                  for j,f in enumerate(p["steps"],1)]
        if not frames:
            return unavailable
        return (f"<b>Matching model: ketone activation then {mode} capture</b>"
                "<p>The halide enters after proton transfer. Equivalent sites are separate paths.</p>"
                "<p>Choose stage 1 and press Play transfer. Then select stage 2 and play again. "
                "Drag the slider to compare before and after. Drawing numbers start at zero: "
                "ketone, alkoxide salt, explicit H, then alkyl halide.</p>"
                + _playback(pd.DataFrame(frames)))
    if reaction in {"Grignard addition", "ester Grignard acyl substitution"}:
        from ._grignard_replay import _ESTER, _intermediate
        from ._grignard_scope import _DRY

        settings = step.get("settings", {})
        if (len(step["inputs"]) != 2 or not all(step["inputs"])
                or profile not in {"", reaction, reaction_conditions[reaction], "Grignard", "RMgX"}
                or settings.keys() - {"solvent", "temperature", "enumerate_faces"}
                or "".join(settings.get("solvent", "").lower().split()) not in _DRY):
            return unavailable
        if reaction == _ESTER and profile not in {"Grignard", "RMgX"}:
            frames = _intermediate(step)
            if frames is None:
                return unavailable
            return ("<b>Matching model: Grignard · ester addition and elimination</b>"
                    "<p>First equivalent only: the transient ketone is not an isolated product. "
                    "The ledger reserves a second equivalent of the same RMgX for ketone addition "
                    "and two hydronium ions for later workup of both alkoxides. MgX+ represents "
                    "the counterion. No proton transfer occurs in this step.</p>" + _panels(frames)
                    + f"<p>Transient ketone: <code>{escape(step['forward_product'])}</code></p>")
        profile = "Grignard"
    keys = [profile] if profile in _profiles else _profiles
    for key, path, row, others in _matches(step, [k for k in keys if k in _donors]):
        flow = generate_mechanism(**_inputs(step, key), path_number=path, show=False)
        frames = flow["steps"]
        if frames.empty or not frames.verified.all():
            continue
        match = flow["candidates"].iloc[path - 1]
        if match.template != row.template or match.products != row.products:
            continue
        html = [f"<b>Matching model: {escape(key)} · {escape(row.mechanism)}</b>",
                f"<p>{escape(flow['reasoning'])}</p>", f"<p>{escape(row.assessment_reason)}</p>"]
        if reaction == "Grignard addition":
            html.append("<p>This step uses one equivalent of RMgX and then one workup proton. "
                        "After ester substitution this is the second equivalent; the displaced "
                        "alkoxide also needs a workup proton and is outside this ketone ledger.</p>")
        html.append(_panels(frames))
        html.append("<p>Other predicted sets: " + escape("; ".join(" + ".join(g) for g in others)
                                                        or "none returned") + "</p>")
        return "".join(html) + escape(" ".join(flow["notes"]))
    return unavailable


def _route_view(w, result, use_structure, *, exact_target=None, replan=None, open_board=None):
    """Build an independent widget for this result; pass raw SMILES to the editor."""
    routes = {r["route"]: r for r in result["routes"].to_dict("records")}
    chains = {i: {} for i in routes}
    for step in result["steps"].to_dict("records"):
        chains[step["route"]][step["step"]] = step
    if "competition" in result:
        for row in result["competition"].to_dict("records"):
            chains[row["route"]][row["step"]]["competition"] = row

    def wrap(text):
        return f'<div style="overflow-wrap:anywhere">{text}</div>'

    def html(text):
        return w.HTML(wrap(text), layout=w.Layout(width="100%"))

    def choose(title, options):
        return w.Dropdown(description=title, options=options, layout=w.Layout(width="100%"))

    header = html(
        f"<b>{escape(result['status'])}</b> · {len(routes)} of {result['found']} routes shown"
        f" · Requested target: <code>{escape(result['target'])}</code>"
        + "<details><summary>Search notes and ranking</summary>"
        + "".join(f"<p>{escape(note)}</p>" for note in result["notes"]) + "</details>"
    )
    if not routes:
        button = w.Button(description="Use target")
        button.on_click(lambda _: use_structure(result["target"]))
        target = html(_molecule(result["target"], "Target"))
        view = w.VBox([header, target, button])
        view._report_html = lambda: header.value + target.value
        return view

    options = []
    for i, route in routes.items():
        checks = []
        if route["unresolved"]:
            checks.append("unresolved stereo")
        if route["target_variants"]:
            checks.append("target variant")
        status = ", ".join(checks) or "exact match"
        options.append((f"{i} · {status} · {route['steps']} steps · {route['missing_count']} missing", i))

    def panel(title, choices):
        selector = choose(title, choices)
        summary = html("")
        tree = html("")
        detail = html("")
        pick = choose("Step", [])
        structure = choose("Structure", [])
        button = w.Button(description="Use structure")
        button.on_click(lambda _: use_structure(structure.value))
        actions = [button]
        replay = w.Button(description="Replay arrows")
        explanation = html("")

        def inspect(_):
            explanation.value = ""
            try:
                chain = chains[selector.value]
                from ._meet import _consistent
                if not _consistent(chain.values()):
                    raise ValueError("Check stock portions and atom origins.")
                if not _enol_ether._continuous(chain.values()):
                    raise ValueError("Check the prepared ketone, stock portions and atom origins.")
                explanation.value = wrap(_replay(chain[pick.value]))
            except (ValueError, RuntimeError) as exc:
                explanation.value = "Replay unavailable: " + escape(str(exc))

        replay.on_click(inspect)
        transfer = []
        if open_board:
            send = w.Button(description="Open in Studio")
            def to_board(_):
                from ._scheme_graph import _from_route
                try:
                    open_board(_from_route(chains[selector.value].values()))
                except ValueError as exc:
                    explanation.value = escape(str(exc))
            send.on_click(to_board)
            transfer.append(send)
        if replan:
            edit = w.Button(description="Edit & replan")
            edit.on_click(lambda _: replan(structure.value))
            edit.tooltip = "Select an intermediate or alternative to require it in the next search."
            def enable_edit(_):
                edit.disabled = structure.value in (None, result["target"])
            structure.observe(enable_edit, "value")
        if exact_target and any(r["target_variants"] for r in routes.values()):
            specify = w.Button(description="Set exact target", disabled=True)
            specify.tooltip = "Load this stereoisomer with exact stereo enabled, then click Compare routes."

            def enable_target(_=None):
                step = chains[selector.value].get(pick.value, {})
                specify.disabled = structure.value not in step.get("target_stereoisomers", ())

            structure.observe(enable_target, "value")
            specify.on_click(lambda _: exact_target(structure.value))
            actions.append(specify)

        def show_step(_=None):
            explanation.value = ""
            steps = chains[selector.value]
            step = steps[pick.value]
            molecules = [("Forward product", step["forward_product"])]
            if step["product"] != step["forward_product"]:
                molecules.append(("Required structure", step["product"]))
            molecules.extend((f"Input {i}", s) for i, s in enumerate(step["inputs"], 1))
            if review := step.get("competition"):
                molecules.extend(("Co-product", s) for s in review["coproducts"])
            for i, group in enumerate(step["other_products"], 1):
                for s in group:
                    label = "Compatible final stereoisomer" if s in step.get("target_stereoisomers", ()) else "Alternative"
                    molecules.append((f"{label} {i}", s))
            for group in step.get("profile_alternatives", ()):
                if group not in step["other_products"]:
                    molecules.extend(("Reagent alternative", s) for s in group)
            structure.options = [(f"{label}: {s}", s) for label, s in molecules]
            structure.index = 0
            if len(actions) > 1:
                enable_target()
            tree.value = wrap(_tree(routes[selector.value], steps, pick.value))
            detail.value = wrap(_details(step))

        def show_route(_=None):
            route = routes[selector.value]
            steps = chains[selector.value]
            review = list(route["review"])
            if route["unresolved"]:
                review.append("Conditional route: the forward model does not establish all required stereo.")
            if any("protection" in s["reaction"] for s in steps.values()):
                review.append("Check that the protecting group survives intervening steps and that "
                              "removal leaves the other functional groups intact.")
            cut_label = "Forward product" if route.get("target_variants") else "Target"
            summary.value = wrap(
                f"<b>Route {selector.value}</b> · {escape(route['comparison'])} "
                f"Longest branch: {route['longest_branch']} · Penalty: {route['penalty']} "
                f"· Minor steps: {route['minor_steps']} · Cautions: {route['caution_count']}"
                + (f"<br>Target carbons traced to stock: {route['stock_carbons']} · "
                   f"Protection/removal steps: {route['mask_steps']}" if "stock_carbons" in route else "")
                + "".join(f"<br>{cut_label} C[{a}]–C[{b}] formed at step {n}: {escape(rx)}"
                          for (a, b), n, rx in route.get("target_cuts", ()))
                + "".join(f"<br>{escape(note)}" for note in review)
            )
            pick.unobserve(show_step, names="value")
            pick.options = [(f"{i} · {s['reaction']}", i) for i, s in steps.items()]
            pick.value = max(steps)
            pick.observe(show_step, names="value")
            show_step()

        pick.observe(show_step, names="value")
        selector.observe(show_route, names="value")
        show_route()
        column = w.VBox([selector, summary, tree, pick, structure, *actions,
                         *([edit] if replan else []), *transfer, detail, replay, explanation],
                        layout=w.Layout(flex="1 1 390px", min_width="0"))
        column._report_html = lambda: summary.value + tree.value + detail.value + explanation.value
        return column

    primary = panel("Route", options)
    panels = w.Box([primary], layout=w.Layout(display="flex", flex_flow="row wrap", width="100%"))
    children = [header]
    if len(routes) > 1:
        compare = w.Checkbox(description="Compare two routes")
        secondary = None

        def toggle(change):
            nonlocal secondary
            if change["new"] and secondary is None:
                current = primary.children[0].value
                secondary = panel("Compare", sorted(options, key=lambda choice: choice[1] == current))
            panels.children = (primary, secondary) if change["new"] else (primary,)

        compare.observe(toggle, names="value")
        children.append(compare)
    view = w.VBox([*children, panels], layout=w.Layout(width="100%"))
    view._report_html = lambda: header.value + "".join(p._report_html() for p in panels.children)
    return view
