"""Offline single-step prediction and electron-flow workspace."""

from html import escape

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .electron_flow import _donors, generate_mechanism
from .prediction import predict_reaction, reagent_reference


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


def _reaction_view(w, shared, use_structure, send_to):
    """Build a per-dashboard reaction editor; no prediction runs on a field edit."""
    profiles = reagent_reference().set_index("reagent")
    wide = dict(style={"description_width": "initial"}, layout={"width": "98%"})

    def row(*children):
        return w.HBox(children, layout={"flex_flow": "row wrap", "align_items": "center"})

    def button(label, action):
        item = w.Button(description=label, layout={"width": "auto"})
        item.on_click(action)
        return item

    reagent = w.Dropdown(description="Reagent", options=sorted(profiles.index), value="NaOEt")
    substrate = w.Text(description="Substrate", **wide)
    partner = w.Text(description="Partner", **wide)
    picker = shared["structure_picker"]
    substrate_picker = picker(substrate)
    partner_box = w.VBox([partner, picker(partner)])
    solvent = w.Text(description="Solvent", placeholder="Optional reaction medium")
    temperature = w.Text(description="Temp (°C)", placeholder="Optional, e.g. -78")
    faces = w.Checkbox(description="Compare ketone faces", indent=False)
    hint = w.HTML()
    message = w.HTML()
    summary = w.HTML()
    selection = w.Dropdown(description="Product", **wide)
    detail = w.HTML()
    start, other, product = (w.Image(format="png") for _ in range(3))
    replay = w.HTML()
    arrows = w.Output()

    def reset(*_):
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
        profile = profiles.loc[reagent.value]
        substrate.value = profile.substrate
        partner.value = profile.second or ""
        solvent.value = temperature.value = ""
        faces.value = False
        reset()

    def inputs():
        try:
            degrees = float(temperature.value) if temperature.value.strip() else None
        except ValueError:
            raise ValueError("Use a number for temperature in °C, or leave it blank.") from None
        return dict(
            substrate=_parse(substrate.value, "substrate"),
            reagent=reagent.value,
            solvent=solvent.value.strip(),
            temperature=degrees,
            enumerate_faces=faces.value and reagent.value in ("NaBH4", "LiAlH4"),
        )

    def inspect(change):
        if change["new"] is None:
            return
        path, smiles = change["new"]
        candidate = report["candidates"].iloc[path - 1]
        product.value = _drawing(_parse(smiles, "product"), f"Path {path} · {candidate['rank']}")
        detail.value = (
            f"<b>Path {path} · {escape(candidate.template)}</b><br>"
            f"{escape(candidate.selectivity)}<br><b>Stereochemistry:</b> "
            f"{escape(candidate.stereo or 'No additional assignment.')}"
        )
        if candidate.geometry_options:
            detail.value += "<br>Unranked geometries: " + escape(", ".join(candidate.geometry_options))
        message.value = ""

    report = None

    def predict(_):
        nonlocal report
        reset()
        try:
            args = inputs()
            second = _parse(partner.value, "partner") if profiles.loc[reagent.value].second else None
            report = predict_reaction(**args, second=second)
            shared["result_callback"](report)
            candidates = report["candidates"]
            summary.value = (
                f"<h4>Competition · {escape(report['status'])}</h4>"
                f"{escape(report['reasoning'])}{_notes(report)}"
            )
            if candidates.empty:
                message.value = summary.value
                return
            start.value = _drawing(args["substrate"], "Substrate · atom indices", True)
            other.layout.display = "none" if second is None else ""
            if second is not None:
                other.value = _drawing(second, "Partner · atom indices", True)
            options = []
            for path, candidate in enumerate(candidates.itertuples(), 1):
                for smiles, formula in zip(candidate.products, candidate.formula):
                    label = f"{path} · {candidate.rank} · {candidate.mechanism} · {formula} · {smiles}"
                    options.append((label, (path, smiles)))
            selection.options = options
            selection.index = 0
            if len(candidates) > 1:
                summary.value += "<ol>" + "".join(
                    f"<li>{escape(c.mechanism)} · {escape(c.rank)} · "
                    f"<code>{escape(' + '.join(c.products))}</code></li>"
                    for c in candidates.itertuples()
                ) + "</ol>"
            mechanism.disabled = reagent.value not in _donors
            if mechanism.disabled:
                replay.value = "Arrow replay is unavailable for this reagent."
            results.layout.display = ""
        except Exception as exc:
            message.value = escape(str(exc))

    def show_steps(_):
        arrows.clear_output()
        with arrows:
            try:
                flow = generate_mechanism(**inputs(), show=True)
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
                partner.value = solvent.value = temperature.value = ""
                reset()
                message.value = "Product loaded as substrate. Choose the next reagent and conditions."
            elif item is save:
                use_structure(smiles)
                message.value = "Product saved to the structure library."
            else:
                send_to(smiles, item.description)
        except Exception as exc:
            message.value = escape(str(exc))

    run = button("Predict reaction", predict)
    run.button_style = "primary"
    next_step = button("Use as substrate", reuse)
    save = button("Save to library", reuse)
    mechanism = button("Show mechanisms", show_steps)
    destinations = [button(name, reuse) for name in ("Spectroscopy", "Workspace", "3D")]
    results = w.VBox([
        summary,
        w.HTML("Compare paths in the product list. Ranks are qualitative; unranked order has no meaning."),
        selection,
        row(start, other, product),
        detail,
        row(next_step, save, *destinations),
        row(mechanism, w.HTML("Replay all supported paths. Match the path number to the product list.")),
        replay,
        arrows,
    ])
    selection.observe(inspect, "value")
    reagent.observe(configure, "value")
    for field in (substrate, partner, solvent, temperature, faces):
        field.observe(reset, "value")
    configure()
    example(None)
    return w.VBox([
        w.HTML("<h3>Reactions &amp; mechanisms</h3>Enter SMILES or load the selected reagent’s example."),
        row(reagent, button("Load example", example)),
        hint,
        substrate,
        substrate_picker,
        partner_box,
        row(solvent, temperature, faces),
        run,
        message,
        results,
    ])
