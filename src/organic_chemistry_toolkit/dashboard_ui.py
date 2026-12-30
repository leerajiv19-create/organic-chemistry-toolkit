from rdkit import Chem
from rdkit.Chem import Draw
from pathlib import Path
from contextlib import contextmanager, redirect_stderr, redirect_stdout
from . import __version__
from IPython.display import display
import inspect
import networkx as nx
import pandas as pd
from matplotlib.figure import Figure
from ._plots import _inline_plots
from ._parameter_help import _help_html, _parameters
from rdkit.Chem import rdMolDescriptors
from .practice import (
    _Catalogue,
    _tool_examples,
    functional_group_quiz,
    mechanism_quiz,
    reaction_class,
    spectroscopy_quiz,
    stereochemistry_quiz,
    synthesis_quiz,
    tool_index,
)
from .chmc42 import _course_pairs, _course_topics, course_quiz
from ._course_examples import _course_lessons
from .prediction import _profiles, _partners, _optional_partners
from .electron_flow import _donors, _surface_keys
from .route_planner import plan_retrosynthesis
from .registry import (
    _exercise_checks,
    _exercise_routes,
    build_registry,
    compare_reactions,
    compatibility_report,
    possible_reactions,
    reaction_registry,
    validate_chemistry,
)
from .core import (
    _require_module,
    aromaticity,
    carbon_nmr,
    carbon_types,
    chirality,
    functional_groups,
    hybridization,
    hydrogen_nmr,
    mirror_image,
    molecule,
    organic,
    partial_charges,
    properties,
    resonance,
    stereoisomers,
    tautomers,
    unsaturation,
    view3D,
)
from .planning import (
    _outcome_labels,
    _syn_explain,
    _syn_image,
    _syn_report_limits,
    _syn_size,
    all_synthesis_paths,
    coupling,
    explain_product,
    find_synthesis,
    multistep_synthesis,
    plan_synthesis,
    reaction_network,
    synthesis_route_table,
)
from .routes import _weights, retrosynthesis_tree
from .reactions import (
    alpha_beta_carbons,
    aromatic_directing,
    coupling_library,
    elimination_products,
    enolate_sites,
    reaction_products,
    reactive_sites,
    retrosynthesis,
)
from .stereochemistry import (
    assign_ez,
    assign_rs,
    axial_equatorial,
    chair_analysis,
    conformer_population,
    meso_check,
    steric_interactions,
)
from .analysis import (
    atom_indices,
    chemical_reactivity,
    conformations,
    conjugation,
    dipole_moment,
    fukui,
    halogen_pattern,
    huckel,
    mass_spec,
    orbital_diagram,
    organic_quiz,
    rotatable_bonds,
    solvent_energy,
    vibrational_frequencies,
)
from .visualization import chair_flip, ir_spectrum
from .lookup import compound_data, list_reactions, reaction_allowed, reaction_info, validate_reactions
from .spectroscopy import cosy, dept_spectrum, hmbc, hsqc, isotope_pattern, predict_c_nmr, predict_h_nmr
from .laboratory import (
    dilution,
    overall_yield,
    purity_correction,
    reaction_table,
    recovery,
    solution_calculator,
)
from .networks import draw_reaction_network, network_compounds
from .quantum import electrostatic_surface, molecular_orbitals
from .mechanisms import mechanism, mechanism_library, validate_mechanisms

_chain_extension_templates = (
    "Grignard formation",
    "Grignard ethylene oxide addition",
    "alcohol to bromide",
    "Grignard acetaldehyde addition",
    "terminal alkene hydroboration",
)

_quiz_topics = {
    "course_quiz": "CHMC42",
    "organic_quiz": "Organic chemistry",
    "synthesis_quiz": "Products",
    "spectroscopy_quiz": "Spectroscopy",
    "functional_group_quiz": "Functional groups",
    "mechanism_quiz": "Mechanisms",
    "stereochemistry_quiz": "Stereochemistry",
}


def _tool_defaults(name, function):
    """Extract editable examples from the catalogue, never execute example code."""
    import ast

    tree = ast.parse(_tool_examples[name][1])
    call = next(
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == name
    )
    params = inspect.signature(function)

    def literal(node):
        if isinstance(node, ast.Name):
            return {
                "rx": [
                    "primary alcohol to aldehyde",
                    "aldehyde to carboxylic acid",
                    "Jones primary alcohol oxidation",
                ],
                "G": "@demo_graph",
                "path": "@demo_path",
            }[node.id]
        if name == "pubchem_section" and isinstance(node, ast.Subscript):
            return "Ethanol"
        if name == "uncertainty" and isinstance(node, ast.Lambda):
            return "ratio"
        return ast.literal_eval(node)

    args = params.bind(
        *[literal(node) for node in call.args], **{kw.arg: literal(kw.value) for kw in call.keywords}
    )
    args.apply_defaults()
    values = dict(args.arguments)
    if name in _quiz_topics:
        values["interactive"] = True
    if name == "reaction_network":
        values["show"] = True
    return values


def _tool_input(key, raw, shared, default):
    """Decode literals or explicit object references; no arbitrary expression execution."""
    import ast, operator

    if not isinstance(raw, str):
        return raw
    raw = raw.strip()
    if not raw:
        if default is inspect.Parameter.empty:
            raise ValueError(f"Enter a value for {key}.")
        return default
    if raw.startswith("@"):
        ref = raw[1:]
        if ref in ("demo_graph", "demo_path"):
            if "demo_graph" not in shared:
                g = reaction_network(
                    "CCO",
                    depth=2,
                    reactions=[
                        "primary alcohol to aldehyde",
                        "aldehyde to carboxylic acid",
                        "Jones primary alcohol oxidation",
                    ],
                    show=False,
                )
                shared.update(demo_graph=g, demo_path=nx.shortest_path(g, "CCO", "CC(=O)O"))
            return shared[ref]
        if ref in ("graph", "path", "result"):
            if shared.get(ref) is None:
                raise ValueError(f"No saved {ref} yet. Run the relevant tool first.")
            return shared[ref]
        from IPython import get_ipython
        import __main__

        namespace = getattr(get_ipython(), "user_ns", vars(__main__))
        if not ref.isidentifier() or ref.startswith("_") or ref not in namespace:
            raise ValueError(f"No notebook variable named {ref}.")
        return namespace[ref]
    if key == "function":
        choices = {
            "ratio": operator.truediv,
            "product": operator.mul,
            "sum": operator.add,
            "difference": operator.sub,
        }
        if raw not in choices:
            raise ValueError("Enter ratio, product, sum, difference or @your_function.")
        return choices[raw]
    if raw == "None":
        return None
    if raw[0] in ("'", '"'):
        return ast.literal_eval(raw)
    if key in ("G", "graph"):
        raise ValueError("Use @demo_graph, @graph or a notebook variable such as @G.")
    if key in (
        "name",
        "name1",
        "name2",
        "second",
        "starting",
        "target",
        "reference",
        "proposed",
        "first",
        "product",
        "smiles",
        "structure",
        "substrate",
        "formula",
    ):
        return int(raw) if raw.isdecimal() and key != "smiles" else raw
    if isinstance(default, str) or key in (
        "reaction",
        "heading",
        "title",
        "filename",
        "output",
        "search",
        "category",
        "assignment",
        "solvent",
        "tab",
    ):
        return raw
    try:
        return ast.literal_eval(raw)
    except (ValueError, SyntaxError):
        if raw[0] in "[{(":
            raise ValueError(f"Check the {key} list, quotes and brackets.") from None
        return raw


def _show_tool_value(name, value):
    """Render results, keeping paired structures, tabular data and graph metadata usable."""
    if value is None:
        return
    if isinstance(value, Chem.Mol):
        print(Chem.MolToSmiles(value))
        display(Draw.MolToImage(value, size=(440, 300)))
    elif isinstance(value, nx.Graph):
        print(f"{value.number_of_nodes()} compounds · {value.number_of_edges()} connections")
        if name == "plan_synthesis" and value.graph.get("routes"):
            display(_Catalogue(value.graph["routes"]))
        elif name == "retrosynthesis_tree":
            display(_Catalogue([dict(molecule=n, **d) for n, d in value.nodes(data=True)]))
        elif name == "reaction_network":
            display(
                _Catalogue(
                    [
                        {"Molecule": f"M{i}", "SMILES": s, "Depth": d["level"]}
                        for i, (s, d) in enumerate(value.nodes(data=True), 1)
                    ]
                )
            )
    elif isinstance(value, pd.DataFrame):
        display(
            _Catalogue(value) if len(value) > 40 and isinstance(value.index, pd.RangeIndex) else value
        )
    elif isinstance(value, tuple):
        for item in value:
            if isinstance(item, Figure):
                continue
            _show_tool_value(name, item)
    elif isinstance(value, dict) and name == "plan_retrosynthesis":
        # Captured stdout is replayed before rich displays. Keep headings with their tables.
        from IPython.display import HTML
        for key, title in (("skeletons", "Carbon skeletons"), ("disconnections", "Target cuts"),
                           ("routes", "Routes shown"), ("steps", "Route steps"),
                           ("competition", "Competing products"), ("ai_review", "AI proposal review")):
            table = value.get(key)
            if isinstance(table, pd.DataFrame) and not table.empty:
                display(HTML(f"<h4>{title}</h4>"))
                _show_tool_value(name, table)
        for note in value["notes"]:
            print(note)
    elif isinstance(value, dict) and name == "aromaticity" and "components" in value:
        display(value["image"])
        display(_Catalogue(value["components"]))
    elif isinstance(value, dict) and name == "build_registry":
        display(
            _Catalogue(
                pd.DataFrame.from_dict(value, orient="index").rename_axis("reaction").reset_index()
            )
        )
    elif isinstance(value, dict) and (name in ("aromaticity", "hybridization", "conjugation", "tautomers",
                                              "chirality", "stereoisomers")
                                      or any(isinstance(x, pd.DataFrame) for x in value.values())):
        for key, part in value.items():
            print(key)
            _show_tool_value(name, part)
    elif isinstance(value, list) and value and all(isinstance(item, dict) for item in value):
        display(_Catalogue(value))
    else:
        display(value)


@contextmanager
def _capture_report():
    """Capture dashboard displays without interrupting ipykernel parent updates."""
    from io import StringIO
    from IPython import get_ipython
    from IPython.core.displaypub import CapturingDisplayPublisher
    from IPython.utils.capture import CapturedIO

    shell = get_ipython()
    original = shell.display_pub if shell is not None else None
    publisher = CapturingDisplayPublisher()
    # ipykernel may set the message parent while a widget callback is still
    # calculating. Install the forwarding method *before* swapping publishers.
    if hasattr(original, "set_parent"):
        publisher.set_parent = original.set_parent
    with redirect_stdout(StringIO()) as stdout, redirect_stderr(StringIO()) as stderr:
        if shell is not None:
            shell.display_pub = publisher
        try:
            yield CapturedIO(stdout, stderr, publisher.outputs)
        finally:
            if shell is not None:
                shell.display_pub = original


def _dashboard_report(title, captured, status="", snapshot=""):
    """Save the calculation, current widget snapshot and isolated 3D viewers."""
    from html import escape
    from tempfile import NamedTemporaryFile
    from base64 import b64encode
    from IPython.display import FileLink

    parts = [
        '<!doctype html><meta charset="utf-8"><title>Organic Chemistry Toolkit</title>',
        "<style>body{max-width:1050px;margin:3em auto;font:16px system-ui;color:#17324a}"
        "h1{color:#006f68}pre,td{white-space:pre-wrap;overflow-wrap:anywhere}"
        "table{border-collapse:collapse}td,th{padding:.5em;border:1px solid #ccc}"
        "img,svg{max-width:100%;height:auto}"
        "@media print{@page{size:landscape;margin:12mm}body{margin:0;font-size:10pt}"
        "button{display:none}div{max-height:none!important;overflow:visible!important}"
        "table{table-layout:fixed;width:100%;font-size:8pt}td,th{white-space:normal!important;"
        "overflow-wrap:anywhere;padding:2px!important;position:static!important}"
        "img,svg,tr{break-inside:avoid}img{max-height:155mm;object-fit:contain}}</style>",
        """<button style="float:right" onclick="document.querySelectorAll('details').forEach(
        d=>d.open=true);window.print()">Print / Save PDF</button>""",
        f"<small>ORGANIC CHEMISTRY TOOLKIT · {__version__}</small>",
        f"<h1>{escape(title)}</h1>",
        status,
        snapshot,
        f"<pre>{escape(captured.stdout + captured.stderr)}</pre>",
    ]
    for output in captured.outputs:
        data = output.data
        if "image/png" in data:
            image = data["image/png"]
            if isinstance(image, bytes):
                image = b64encode(image).decode("ascii")
            parts.append(f'<img src="data:image/png;base64,{image}">')
        elif "image/svg+xml" in data:
            parts.append(data["image/svg+xml"])
        elif data.get("application/3dmoljs_load.v0") and data["application/3dmoljs_load.v0"] == data.get("text/html"):
            # Keep py3Dmol's model and rendering commands isolated from the report.
            parts.append(
                '<p>Interactive 3D view · requires internet access for 3Dmol.js and WebGL.</p>'
                '<iframe title="3D molecular view" sandbox="allow-scripts" '
                'style="width:100%;height:480px;border:0" srcdoc="'
                + escape(data["text/html"]) + '"></iframe>'
            )
        elif "text/html" in data and "<script" not in data["text/html"].lower():
            parts.append(data["text/html"])
        else:
            parts.append(
                "<pre>" + escape(data.get("text/plain", "Interactive view omitted.")) + "</pre>"
            )
    with NamedTemporaryFile(
        mode="w", encoding="utf-8", prefix="toolkit-", suffix=".html", dir=".", delete=False
    ) as f:
        f.write("\n".join(parts))
    return FileLink(Path(f.name).name)


def dashboard(tab="Home"):
    """Open Home, a workspace or any function. Try dashboard('CHMC42') for course practice."""
    from ._dashboard_shell import _Shell, _preview
    from html import escape
    from IPython.display import HTML, clear_output

    shared = {"graph": None, "path": None}
    w = _require_module("ipywidgets", "%pip install ipywidgets>=8")

    def line(*items):
        return w.Box(items, layout=w.Layout(display="flex", flex_flow="row wrap", align_items="center"))

    def field(cls, label, **kw):
        return cls(
            description=label,
            style={"description_width": "initial"},
            layout=w.Layout(width="440px", max_width="100%"),
            **kw,
        )

    def text(label, value=""):
        return field(w.Text, label, value=value)

    def select(label, options, value=None):
        return field(w.Dropdown, label, options=options, **({} if value is None else {"value": value}))

    def check(label, value=False):
        return w.Checkbox(description=label, value=value, indent=False, layout=w.Layout(width="auto"))

    def button(label, icon, primary=False):
        b = w.Button(description=label, icon=icon, layout=w.Layout(width="auto", min_width="100px"))
        if primary:
            b.style.button_color = "#006f68"
            b.style.text_color = "white"
        return b

    def note(msg):
        return w.HTML(f'<div style="padding:5px 2px;line-height:1.5">{msg}</div>')

    def listen(control, func):
        control.observe(lambda change: func(), names="value")

    def visible(control, yes):
        control.layout.display = "" if yes else "none"

    def use_structure(s):
        from .naming import structure_name
        s = structure_name(s, online=False)["smiles"]
        saved = shell.saved
        saved.options = [v for v in saved.options if v != s] + [s]
        saved.value = s
        shell.notice.value = "Saved structure: " + escape(s)

    def send_to(s, destination):
        if destination == "3D":
            shell.go("view3D")
            shared["choose_function"]("view3D")["name"].value = s
        else:
            shell.go(destination)
            if destination == "Workspace":
                shared["load_structure"](s)
            elif destination == "Spectroscopy":
                shared["add_spectral_candidate"](s)

    def structure_picker(control, *, layout_changed=None):
        """Create the editor only when requested, never for every Index example."""
        trigger = button("Draw or recall · " + control.description, "pencil")
        body = w.VBox()

        def toggle(_):
            if body.children:
                body.children = ()
                return
            from ._retro_extras import _drawing
            choices = select("Library", list(shell.saved.options))
            recall = button("Use saved", "arrow-right")
            save_mol = button("Save molecule", "plus")
            preview = w.HTML()
            try:
                editor = _drawing(control)
            except (ImportError, OSError):
                editor = note("Paste SMILES in the field above. Drawing needs anywidget and local Ketcher.")

            def update(_=None):
                s = control.value.strip()
                preview.value = (_preview(s, drawing=getattr(control, "_aromatic_layout", None))
                                 if s and s != "?" and not s.startswith("formula:") else "")

            if layout_changed and hasattr(editor, "revision"):
                def use_layout(_):
                    from .core import _aromatic_drawing
                    control._aromatic_layout = _aromatic_drawing(editor.molfile, control.value.strip())
                    update()
                    if control._aromatic_layout is None:
                        preview.value += "<br>Could not match the drawing to its SMILES. Using automatic layout."
                    layout_changed()

                editor.observe(use_layout, "revision")

            def load(_):
                if choices.value:
                    control.value = choices.value
                    if hasattr(editor, "load_id"):
                        editor.smiles = control.value
                        editor.load_id += 1

            def store(_):
                try:
                    use_structure(control.value.strip())
                except ValueError as exc:
                    preview.value = escape(str(exc))
                    return
                choices.options = list(shell.saved.options)
                choices.value = shell.saved.value

            recall.on_click(load)
            save_mol.on_click(store)
            control.observe(update, "value")
            body.children = (line(choices, recall, save_mol), preview, editor)
            def cleanup():
                control.unobserve(update, "value")
                if layout_changed and hasattr(editor, "revision"):
                    editor.unobserve(use_layout, "revision")
            body.cleanup = cleanup
            update()

        def click(b):
            if body.children:
                body.cleanup()
            toggle(b)

        trigger.on_click(click)
        return w.VBox([trigger, body])

    def compound(control):
        s = control.value.strip()
        if not s:
            raise ValueError(f"Enter {control.description.lower()}.")
        return int(s) if s.isdecimal() else s

    def route_message(graph):
        return {
            "found": "Route found",
            "found_partial": "Route found · search limited",
            "limit_reached": "Search limit reached · no route found",
            "not_found": "No route found within the selected steps and templates",
        }[graph.graph["status"]]

    def panel(title, hint, controls, calculate, label="Run", *, routes=None, reset_inputs=None,
              exact_target=None, replan=None):
        run = button(label, "play", True)
        reset = button("Reset", "undo")
        save = button("Export HTML", "download")
        save.disabled = True
        status = w.HTML()
        result = w.Output(layout=w.Layout(width="100%", overflow="auto"))
        interactive = w.VBox()
        link = w.Output()
        last = None

        def execute(_):
            nonlocal last
            run.disabled = True
            save.disabled = True
            status.value = "<i>Calculating…</i>"
            result.clear_output()
            link.clear_output()
            last = None
            interactive.children = ()
            try:
                with _inline_plots(), _capture_report() as report, pd.option_context(
                    "display.max_columns", None, "display.max_rows", None, "display.max_colwidth", None
                ):
                    message = calculate()
                if isinstance(message, w.Widget):
                    interactive.children = (message,)
                elif routes and routes():
                    from ._route_view import _route_view
                    interactive.children = (_route_view(w, ui.last_result, lambda s: send_to(s, "Workspace"),
                                                         exact_target=exact_target, replan=replan,
                                                         open_board=open_board),)
                with result:
                    report.show()
                last = report
                save.disabled = False
                status.value = (
                    "<b>" + escape(message if isinstance(message, str) else "Complete") + "</b>"
                )
            except Exception as exc:
                status.value = f"<b>Check inputs:</b> {escape(str(exc))}"
            finally:
                run.disabled = False

        def export(_):
            if last is not None:
                try:
                    with link:
                        clear_output(wait=True)
                        snapshot = ""
                        if interactive.children:
                            snapshot = interactive.children[0]._report_html()
                        display(_dashboard_report(title, last, status.value, snapshot))
                except OSError as exc:
                    status.value = "Export failed: " + escape(str(exc))

        def restore(_):
            if reset_inputs is not None:
                reset_inputs()
                clear_previous()
                return
            # Rebuild just this panel so dependent dropdowns return to their initial states.
            tabs.children[names.index(title)].children = (factories[title](),)

        def clear_previous():
            nonlocal last
            interactive.children = ()
            last = None
            save.disabled = True
            status.value = ""
            result.clear_output()
            link.clear_output()

        def input_changed():
            # Avoid sending clear-output messages on every subsequent keystroke.
            if last is not None or status.value:
                clear_previous()

        for control in controls:
            if getattr(control, "description", None) in (
                "Workflow",
                "Reverse search",
                "Check",
                "Course topic",
                "Function",
            ):
                listen(control, clear_previous)
        for control in controls:
            for child in (control, *getattr(control, "children", ())):
                if isinstance(child, w.Button) and child.description in (
                    "Load exercise",
                    "Load diol example",
                    "Load route example",
                ):
                    child.on_click(lambda _: clear_previous())
        run.on_click(execute)
        reset.on_click(restore)
        save.on_click(export)
        frame = w.VBox([note(hint).add_class("octk-guidance"), *controls,
                        line(run, reset, save), status, link, interactive, result])
        frame.run_button = run
        frame.clear_previous = clear_previous
        frame.input_changed = input_changed
        return frame

    def analysis(title, hint, default, actions, *, proton_controls=(), preview=None):
        mol = text("Molecule", default)
        if title == "Spectroscopy":
            shared["spectral_molecule"] = mol
        action = select("Analysis", list(actions))

        def calculate():
            name = compound(mol)
            print(f"{action.value}  ·  {name}")
            analyze = actions[action.value]
            if preview is not None:
                preview(name, analyze)
            value = analyze(name)
            if value is not None:
                display(value)

        frame = panel(title, hint, [mol, structure_picker(mol), action, *proton_controls], calculate)
        listen(mol, frame.input_changed)
        listen(action, frame.input_changed)
        if proton_controls:
            def update_proton_controls():
                for control in proton_controls:
                    visible(control, action.value in ("¹H NMR · drawing + shifts", "¹H predicted shifts"))
            listen(action, update_proton_controls)
        return frame

    def molecules():
        return analysis(
            "Molecules",
            "Inspect a structure or its properties.",
            "CCOC(C)=O",
            {
                "Properties & structure": properties,
                "Functional groups": functional_groups,
                "Atom numbers": atom_indices,
                "Hybridization": hybridization,
                "Aromaticity": aromaticity,
                "Partial charges": partial_charges,
                "Unsaturation": unsaturation,
                "Resonance": resonance,
                "Tautomers": tautomers,
                "3D viewer · py3Dmol": view3D,
                "Carbon types": carbon_types,
                "Conjugation": conjugation,
                "Rotatable bonds": rotatable_bonds,
                "Reactive sites": reactive_sites,
                "Combined report": organic,
            },
        )

    def validation():
        audit = select("Check", ["Template syntax", "Chemistry examples", "Mechanism drawings",
                                 "Chemistry Online · 48 exercises"])

        def run():
            if audit.value.startswith("Chemistry Online"):
                checks = _exercise_checks()
                passed = checks.Result.eq("Pass")
                print(f"{passed.sum()} / {len(checks)} checks passed. Rows test specified steps, not automatic discovery.")
                print("Connectivity ignores stereochemistry. Stereo requires isomeric identity. "
                      "& joins co-products; | introduces a partner; ^ swaps inputs.")
                display(_Catalogue(checks))
                return "Checks passed" if passed.all() else "Review failed checks"
            if audit.value == "Template syntax":
                validate_reactions()
            elif audit.value == "Mechanism drawings":
                validate_mechanisms()
            else:
                display(validate_chemistry()["checks"])

        return panel("Validation", "Check templates, mechanisms or worked examples. To search for a route, "
                     "open Synthesis → Plan a route.", [audit], run, "Run validation")

    def synth(named=False):
        workflows = ["Single reaction", "Coupling"] if named else [
            "Synthesis Studio",
            "Find matching reactions",
            "Reaction network",
            "Plan a route",
            "Multistep synthesis",
            "Compare reactions",
            "Compatibility & classification",
            "Reactive sites & elimination",
            "Reaction library",
        ]
        mode = select(
            "Workflow",
            workflows,
            "Reaction network" if not named and tab.casefold() in ("network", "reaction network") else None,
        )
        first = text("Starting material", "CC(O)CC")
        second = text("Second reactant", "CCO")
        goal = text("Target", "CCC(C)=O")
        prefix = "template" if named else "synthesis"
        shared[prefix + "_fields"] = {"Starting material": first, "Second reactant": second, "Target": goal}
        shared[prefix + "_mode"] = mode
        category = select(
            "Category", ["All"] + sorted({d["category"] for d in reaction_registry.values()})
        )
        rx = select("Reaction", ["secondary alcohol to ketone"])
        search = text("Filter reactions")
        detail = note("")
        major = check("Major only")
        draw = check("Show structures", True)
        explain = check("Explain products", True)
        strategy = select("Rank by", list(_weights))
        steps = field(w.IntSlider, "Maximum steps", min=1, max=12, value=2)
        diol_example = button("Load diol example", "flask")

        def load_diol(_):
            first.value = "C=CCBr"
            goal.value = "CC(O)CCCCCO"
            steps.value = 6
            limit.value = 500
            strategy.value = "shortest"
            top.value = 1
            reagents.value = ""
            major.value = extras.value = False
            draw.value = True
            shortlist.value = "\n".join(_chain_extension_templates)
            subset.value = True
            hint.value = "Allyl bromide → heptane-1,6-diol. Six-step limit, five allowed templates (one is reused). Click Run synthesis. Structural model only."

        diol_example.on_click(load_diol)
        exercises = _exercise_routes()
        exercise = select(
            "Chemistry Online",
            [
                (f"{part} · {d['max_steps']} steps · {d['target']}", part)
                for part, d in exercises.items()
            ],
            "36",
        )
        load = button("Load exercise", "book")
        exercise_row = line(exercise, load)

        def load_exercise(_):
            d = exercises[exercise.value]
            first.value, goal.value = d["starting"], d["target"]
            steps.value, limit.value = d["max_steps"], d["max_nodes"]
            strategy.value = "shortest"
            top.value = 1
            reagents.value = "; ".join(d["reagents"])
            major.value = extras.value = False
            draw.value = True
            shortlist.value = "\n".join(d["reactions"])
            subset.value = True
            hint.value = f"Exercise {escape(exercise.value)} · Click Run synthesis. The suggested templates and partners narrow the search. The planner chooses their order and can find a different route. Use Validation to check the specified sequence."

        load.on_click(load_exercise)
        limit = field(w.IntSlider, "Node limit", min=10, max=3000, value=100, step=10)
        top = field(w.IntSlider, "Routes to compare", min=1, max=10, value=3)
        reagents = text("Available partners")
        extras = check("Expand small co-products")
        search_help = note(
            "For couplings, enter available partners as SMILES separated by semicolons. Leave blank for single-input reactions."
        )
        # A network is local to this dashboard. Changing any search input invalidates the graph.
        start = text("Network start", "CCO")
        depth = field(w.IntSlider, "Depth", min=1, max=5, value=2)
        cap = field(w.IntSlider, "Max compounds", min=2, max=50, value=20)
        forward = check("Draw forward arrows only", False)
        view = select(
            "Network view",
            ["Draw network", "Compound list", "Shortest route", "All routes", "Route table"],
        )
        destination = select("Destination", [])
        path_limit = field(w.IntSlider, "Max routes", min=1, max=20, value=5)
        route_length = field(w.IntSlider, "Max route steps", min=1, max=12, value=5)
        graph_note = note("")
        graph = None
        picker = select("Add template", sorted(reaction_registry, key=str.casefold))
        add = button("Add", "plus")
        clear = button("Clear list", "trash")
        default_rx = (
            "primary alcohol to aldehyde\naldehyde to carboxylic acid\nJones primary alcohol oxidation"
        )
        shortlist = field(w.Textarea, "Templates", value=default_rx, rows=4)
        sequence = field(
            w.Textarea, "Steps", value="secondary alcohol to ketone\nNaBH4 ketone reduction", rows=4
        )
        compare = field(
            w.Textarea, "Compare", value="secondary alcohol to ketone\nalcohol dehydration", rows=3
        )
        display_limit = field(w.BoundedIntText, "Product sets per reaction", min=1, max=1000, value=3)
        choices = text("Choose intermediates")
        automatic = check("Follow a unique major product", True)
        subset = check("Restrict to listed templates")
        picker_row = line(picker, add, clear)

        def active_list():
            return {"Multistep synthesis": sequence, "Compare reactions": compare}.get(
                mode.value, shortlist
            )

        def append_template(_):
            area = active_list()
            name = picker.value
            if area is sequence and name in coupling_library:
                name += " | " + second.value.strip()
            area.value = (area.value.rstrip() + "\n" + name).lstrip()

        add.on_click(append_template)
        clear.on_click(lambda _: setattr(active_list(), "value", ""))

        def templates():
            items = [s.strip() for s in active_list().value.splitlines() if s.strip()]
            if not items:
                raise ValueError("Add a template or type one reaction name per line.")
            return items

        def partners():
            return [s.strip() for s in reagents.value.split(";") if s.strip()]

        def invalidate():
            nonlocal graph
            graph = None
            destination.options = []
            view.value = "Draw network"
            view.disabled = True
            graph_note.value = (
                "Run synthesis to build the network. Then choose a Network view and run again."
            )

        for item in (start, depth, cap, shortlist, reagents, major, extras):
            listen(item, invalidate)
        invalidate()

        def network():
            nonlocal graph
            if graph is None:
                names_used = templates()
                if not partners() and any(n in coupling_library for n in names_used):
                    raise ValueError("A coupling needs at least one available partner, e.g. CCO.")
                graph = reaction_network(
                    compound(start),
                    depth=depth.value,
                    max_nodes=cap.value,
                    reactions=names_used,
                    show=False,
                    major_only=major.value,
                    expand_byproducts=extras.value,
                    reagents=partners(),
                )
                labels = [
                    (f"M{i} · {s}", s) for i, s in enumerate(graph, 1) if s != graph.graph["start"]
                ]
                destination.options = labels
                if labels:
                    destination.value = labels[-1][1]
                view.disabled = False
                graph_note.value = f"<b>{len(graph)} compounds · {graph.number_of_edges()} connections.</b> Change Network view, then click Run synthesis again. Editing the search settings rebuilds the graph."
            else:
                _syn_report_limits(graph)
            shared["graph"] = graph
            shared["path"] = None
            origin = graph.graph["start"]
            products.options = [s for s in graph if s != origin]
            print("Network start:", origin, "· depth", depth.value, "·", view.value)
            print("Templates:", "; ".join(templates()))
            if view.value == "Draw network":
                draw_reaction_network(graph, forward_only=forward.value)
                display(
                    _Catalogue(
                        [
                            {
                                "Label": f"M{i}",
                                "SMILES": s,
                                "Formula": rdMolDescriptors.CalcMolFormula(d["mol"]),
                                "Depth": d["level"],
                            }
                            for i, (s, d) in enumerate(graph.nodes(data=True), 1)
                        ]
                    )
                )
                if len(graph) == 1:
                    print("No new compounds. Check the starting structure, templates and partner list.")
            elif view.value == "Compound list":
                network_compounds(graph)
            elif not destination.value:
                print("There is no second compound to route to. Edit the network inputs.")
            elif view.value == "All routes":
                all_synthesis_paths(
                    graph,
                    origin,
                    destination.value,
                    max_steps=route_length.value,
                    max_paths=path_limit.value,
                )
            else:
                path = find_synthesis(
                    graph, origin, destination.value, show=view.value == "Shortest route"
                )
                shared["path"] = path
                if path and view.value == "Route table":
                    display(synthesis_route_table(graph, path))

        site = select(
            "Analysis",
            [
                "Reactive sites",
                "Alpha and beta carbons",
                "Enolate sites",
                "Aromatic directors",
                "Elimination products",
            ],
        )
        leaving = select("Leaving group", ["all", "halide", "alcohol", "tosylate", "mesylate"])
        bulky = check("Bulky base")
        library = select(
            "Show", ["Template details", "All reaction names", "Registry", "Mechanism illustration"]
        )
        mech = select("Mechanism", sorted(mechanism_library))
        hint = note("")

        def info():
            d = reaction_registry.get(rx.value)
            detail.value = (
                f'<b>Model:</b> {escape(d["conditions"] or "No conditions listed")} · {d["reactants"]} input(s)'
                if d
                else "No matching reaction names."
            )
            visible(
                second,
                mode.value in ("Coupling", "Multistep synthesis")
                or (
                    mode.value == "Compatibility & classification"
                    and d is not None
                    and d["reactants"] == 2
                ),
            )

        def update_names():
            size = {"Single reaction": 1, "Coupling": 2}.get(mode.value)
            options = sorted(
                [
                    n
                    for n, d in reaction_registry.items()
                    if (not size or d["reactants"] == size)
                    and category.value in ("All", d["category"])
                    and search.value.strip().casefold() in n.casefold()
                ],
                key=str.casefold,
            )
            old = rx.value
            rx.options = options
            preferred = "esterification" if size == 2 else "secondary alcohol to ketone"
            if options:
                rx.value = old if old in options else preferred if preferred in options else options[0]
            info()

        board = w.VBox()
        if not named:
            shared["board"] = board
        controls = [
            board, diol_example,
            exercise_row,
            first,
            start,
            second,
            goal,
            category,
            search,
            rx,
            detail,
            library,
            mech,
            site,
            leaving,
            bulky,
            strategy,
            steps,
            limit,
            top,
            subset,
            picker_row,
            shortlist,
            sequence,
            compare,
            display_limit,
            choices,
            automatic,
            search_help,
            reagents,
            depth,
            cap,
            extras,
            major,
            draw,
            explain,
            graph_note,
            view,
            forward,
            destination,
            route_length,
            path_limit,
        ]

        def arrange():
            m = mode.value
            show = []
            if m == "Synthesis Studio":
                from ._whiteboard import _whiteboard
                hint.value = ("<b>Synthesis Studio</b> · One project, two layouts. Load an example or edit "
                              "your scheme, then click <b>Run synthesis</b>. Use ? for gaps.")
                if not board.children:
                    board.children = (_whiteboard(w, shared, clear_synthesis, lambda: frame.run_button.click()),)
                show = [board]
            elif m == "Reaction network":
                hint.value = "Start here: leave the example filled in and click <b>Run synthesis</b>. M1 is the start; arrow numbers refer to the reaction legend. Use Add or edit one template per line."
                show = [
                    start,
                    picker_row,
                    shortlist,
                    search_help,
                    reagents,
                    depth,
                    cap,
                    extras,
                    major,
                    graph_note,
                    view,
                ]
                if view.value == "Draw network":
                    show.append(forward)
                if view.value in ("Shortest route", "All routes", "Route table"):
                    show.append(destination)
                if view.value == "All routes":
                    show.extend([route_length, path_limit])
            elif m == "Plan a route":
                hint.value = "Search from a starting molecule to a known target. Restrict the templates for a faster, focused search."
                show = [
                    diol_example,
                    exercise_row,
                    first,
                    goal,
                    strategy,
                    steps,
                    limit,
                    top,
                    subset,
                    search_help,
                    reagents,
                    extras,
                    major,
                    draw,
                ]
                if subset.value:
                    show.extend([picker_row, shortlist])
            elif m == "Multistep synthesis":
                hint.value = "One step per line. Use <b>reaction | second SMILES</b> for a coupling. To choose a product, enter <b>1=CCCCO</b> (step 1); separate multiple choices with semicolons."
                show = [first, picker_row, sequence, choices, automatic, major, draw]
            elif m == "Compare reactions":
                hint.value = ("Enter one single-input reaction per line. Product sets per reaction "
                              "(max_display) limits drawings only. The table includes all returned sets.")
                show = [first, picker_row, compare, draw, display_limit]
            elif m == "Reactive sites & elimination":
                hint.value = "For elimination try CC(Br)CC. For aromatic directors try Oc1ccccc1."
                show = [first, site]
                if site.value == "Elimination products":
                    show.extend([leaving, bulky])
            elif m == "Reaction library":
                hint.value = "Inspect template rules, browse names or display a teaching mechanism."
                show = [library]
                if library.value == "Template details":
                    show.extend([category, search, rx, detail])
                elif library.value == "All reaction names":
                    show.append(search)
                elif library.value == "Mechanism illustration":
                    show.append(mech)
            elif m == "Find matching reactions":
                hint.value = "List matching single-input reactions. Choose All to search every category."
                show = [first, category]
            else:
                hint.value = "Select a template. A coupling needs two inputs in the order specified by the template."
                show = [first, category, search, rx, detail]
                if m != "Compatibility & classification":
                    show.extend([major, draw, explain])
            for item in controls:
                visible(item, item in show)
            info()

        def switch():
            category.value = "All"
            search.value = ""
            update_names()
            arrange()

        listen(rx, info)
        listen(mode, switch)
        for item in (category, search):
            listen(item, update_names)
        for item in (site, library, view, subset):
            listen(item, arrange)

        products = select("Product or intermediate", [])
        inspect_button = button("Predict spectra", "line-chart")
        handoff = line(products, inspect_button)
        visible(handoff, False)

        def update_products(_):
            visible(handoff, bool(products.options))
            if products.options:
                products.index = 0

        products.observe(update_products, names="options")
        listen(mode, lambda: setattr(products, "options", ()))

        def open_spectra(_):
            if products.value:
                shell.go("Spectroscopy")
                shared["inspect_product"](products.value)

        inspect_button.on_click(open_spectra)

        def calculate():
            products.options = ()
            m = mode.value
            if m == "Synthesis Studio":
                return board.children[0].calculate()
            if m == "Reaction network":
                return network()
            if m == "Reaction library":
                if library.value == "All reaction names":
                    list_reactions(search.value.strip() or None)
                elif library.value == "Registry":
                    display(
                        _Catalogue.from_dict(build_registry(), orient="index")
                        .rename_axis("reaction")
                        .reset_index()[["reaction", "category", "reactants", "conditions"]]
                        .pipe(_Catalogue)
                    )
                elif library.value == "Mechanism illustration":
                    mechanism(mech.value)
                elif rx.value:
                    reaction_info(rx.value)
                else:
                    raise ValueError("Clear the filter or choose another category.")
                return
            a = compound(first)
            print(m, "·", a)
            if m == "Plan a route":
                target = compound(goal)
                print("Target:", target, "·", strategy.value)
                g = plan_synthesis(
                    a,
                    target,
                    max_steps=steps.value,
                    max_nodes=limit.value,
                    strategy=strategy.value,
                    top_n=top.value,
                    major_only=major.value,
                    show=draw.value,
                    reactions=templates() if subset.value else None,
                    reagents=partners(),
                    expand_byproducts=extras.value,
                )
                if not draw.value and g.graph["routes"]:
                    ranked = g.graph["routes"]
                    display(pd.DataFrame(ranked, index=pd.RangeIndex(1, len(ranked) + 1, name="Route")))
                shared["graph"] = g
                shared["path"] = g.graph["path"]
                return route_message(g)
            if m == "Multistep synthesis":
                items = []
                for s in templates():
                    parts = [p.strip() for p in s.split("|", 1)]
                    items.append(parts[0] if len(parts) == 1 else tuple(parts))
                selected = {}
                for item in choices.value.split(";"):
                    if not item.strip():
                        continue
                    key, sep, val = item.partition("=")
                    if (
                        not sep
                        or not key.strip().isdigit()
                        or not 1 <= int(key) <= len(items)
                        or not val.strip()
                    ):
                        raise ValueError("Choose a valid step and product, e.g. 1=CCCCO")
                    selected[int(key)] = val.strip()
                r = multistep_synthesis(
                    a,
                    items,
                    select=selected,
                    auto_major=automatic.value,
                    major_only=major.value,
                    return_details=True,
                )
                print("Status:", r["status"], "· last molecule:", r["final_smiles"])
                products.options = list(dict.fromkeys(step["selected"] for step in r["steps"]
                                                       if step["selected"]))
                display(
                    pd.DataFrame(r["steps"])[
                        ["step", "reactant", "reaction", "second", "candidates", "selected"]
                    ]
                )
                if r["status"] == "select_product":
                    print(
                        "Choose intermediates: enter the step number, = and a candidate SMILES, then rerun."
                    )
                if draw.value:
                    structures = [molecule(a)] + [
                        molecule(step["selected"]) for step in r["steps"] if step["selected"]
                    ]
                    display(
                        Draw.MolsToGridImage(
                            structures,
                            legends=["Start"] + [f"Step {i}" for i in range(1, len(structures))],
                        )
                    )
                if r["status"] != "complete":
                    outcome = {"no_match": "No matching product", "select_product": "Choose a product",
                               "blocked": "Blocked by restrictions"}[r["status"]]
                    return f"{outcome} at step {len(r['steps'])} · incomplete sequence"
                return "Sequence complete"
            if m == "Compare reactions":
                if any(n in coupling_library for n in templates()):
                    raise ValueError("Use single-input templates here. For two inputs choose Reactions → Named template → Coupling.")
                display(_Catalogue(compare_reactions(a, templates(), show=draw.value,
                                                      max_display=display_limit.value)))
                return
            if m == "Reactive sites & elimination":
                if site.value == "Elimination products":
                    value = elimination_products(a, leaving_group=leaving.value, bulky_base=bulky.value)
                    if value is not None:
                        print("Rank compares substitution only. A drawn double bond does not assign E/Z "
                              "geometry or establish which stereoisomer forms.")
                else:
                    if site.value == "Alpha and beta carbons":
                        print("This view counts from a carbonyl (C=O): alpha is the adjacent carbon, "
                              "beta is one farther away. It does not count from a halide.")
                        if not molecule(a).HasSubstructMatch(Chem.MolFromSmarts("[CX3]=[OX1]")):
                            return "No carbonyl found · for alkyl halides choose Elimination products"
                    value = {
                        "Reactive sites": reactive_sites,
                        "Alpha and beta carbons": alpha_beta_carbons,
                        "Enolate sites": enolate_sites,
                        "Aromatic directors": aromatic_directing,
                    }[site.value](a)
                if value is not None:
                    display(value)
                return
            if m == "Find matching reactions":
                matches = possible_reactions(a, None if category.value == "All" else category.value)
                if matches.empty:
                    print("No matching templates in this category.")
                else:
                    display(_Catalogue(matches))
                return
            if not rx.value:
                raise ValueError("Clear the filter or choose another category.")
            b = compound(second) if reaction_registry[rx.value]["reactants"] == 2 else None
            if b is not None:
                print("Second reactant:", b)
            print(rx.value, "·", reaction_registry[rx.value]["conditions"])
            if m == "Compatibility & classification":
                r = compatibility_report(a, rx.value, b)
                print(r["scope"], "·", "Restriction triggered" if r["blocked"] else
                      "No listed restriction triggered. This alone does not establish a match.")
                for msg in r["protection_review"]:
                    print(msg)
                display(pd.DataFrame(r["sites"]), reaction_class(a, rx.value, b))
                if not all(site["matches"] for site in r["sites"]):
                    return "No matching template site"
                if r["blocked"]:
                    return "Matching site · blocked by restrictions"
                return "Product found" if r["outcomes"] else "Matching site · no product returned"
            if explain.value:
                from .planning import _display_explanation
                r = explain_product(a, rx.value, b, major_only=major.value, return_details=True)
                inputs = [molecule(a)] + ([molecule(b)] if b is not None else [])
                _display_explanation(r, inputs, 12, draw.value)
            else:
                r = (
                    reaction_products(a, rx.value, major_only=major.value, return_details=True)
                    if b is None
                    else coupling(a, b, rx.value, major_only=major.value, return_details=True)
                )
                inputs = [molecule(a)] + ([molecule(b)] if b is not None else [])
                _syn_explain(inputs, r)
                if r["outcomes"]:
                    display(_Catalogue(r["ranked_outcomes"]))
                    if draw.value:
                        display(
                            _syn_image(
                                inputs,
                                r["outcomes"][:12],
                                labels=_outcome_labels(r, 12),
                            )
                        )
                else:
                    print("No products. Check the substrate and reactant order.")
            # Keep replay witnesses in the explanation, not the product picker.
            groups = r.get("product_outcomes", r["outcomes"])
            products.options = list(dict.fromkeys(s for group in groups for s in group))

        forms = []
        for item in controls:
            forms.append(item)
            if item in (first, second, goal, start):
                chooser = structure_picker(item)
                chooser.layout.display = item.layout.display
                item.layout.observe(lambda change, c=chooser: setattr(c.layout, "display", change.new),
                                    "display")
                forms.append(chooser)
        frame = panel(
            "Reactions" if named else "Synthesis",
            "Choose a template for one or two reactants." if named else
            "Choose a workflow. For a map of possible products, select <b>Reaction network</b>.",
            [hint, *forms, handoff],
            calculate,
            "Run template" if named else "Run synthesis",
            reset_inputs=(lambda: shared["reset_template"]()) if named else None,
        )

        def clear_synthesis():
            products.options = ()
            frame.clear_previous()

        for item in (first, second, goal, start, rx, category, search, strategy, steps, limit, top,
                     subset, shortlist, sequence, compare, display_limit, choices, automatic, reagents, depth, cap,
                     extras, major, draw, explain, site, leaving, bulky, library, mech, view, forward,
                     destination, route_length, path_limit):
            listen(item, clear_synthesis)
        listen(mode, clear_synthesis)
        switch()
        if named:
            return w.VBox([mode, frame])
        view_mode = w.ToggleButtons(description="Studio", options=["Scheme", "Sequences"]).add_class("octk-modes")
        shared["studio_view"] = view_mode
        body = w.VBox()

        def show_view():
            studio_active = mode.value == "Synthesis Studio"
            visible(view_mode, studio_active)
            body.children = (sequences() if studio_active and view_mode.value == "Sequences" else frame,)

        listen(mode, show_view)
        listen(view_mode, show_view)
        show_view()
        return w.VBox([mode, view_mode, body])

    def open_board(project):
        shell.go("Synthesis")
        shared["studio_view"].value = "Scheme"
        shared["synthesis_mode"].value = "Synthesis Studio"
        shared["board"].children[0].load(project)

    def retro():
        target = text("Target", "CCOC(C)=O")
        ai = "AI proposals · ZINC stock"
        skeletons = "Skeletons and cuts"
        modes = ["Precursor tree", "One step", "Compare routes", skeletons]
        if (Path.home() / ".octk/aizynthfinder/config.yml").is_file():
            modes.append(ai)
        kind = select("Reverse search", modes)
        editor = structure_picker(target)
        editor.children[0].description = "Draw target"
        depth = field(w.IntSlider, "Depth", min=1, max=4, value=2)
        limit = field(w.IntSlider, "Node limit", min=5, max=100, value=30, step=5)
        stock = text("In stock · separate with ;", "CCO")
        addition = text("Stock molecule")
        append = button("Add to inventory", "plus")
        error = w.HTML()
        def add_stock(_):
            from .naming import structure_name
            try:
                s = structure_name(addition.value.strip(), online=False)["smiles"]
            except ValueError as exc:
                error.value = escape(str(exc))
                return
            items = [v.strip() for v in stock.value.split(";") if v.strip()]
            # Two ordered captures can consume identical but separate portions.
            stock.value = "; ".join([*items, s])
            error.value = ""
        append.on_click(add_stock)
        inventory = w.Accordion(children=[w.VBox([line(addition, append), error, structure_picker(addition)])],
                                selected_index=None)
        inventory.set_title(0, "Draw or recall a stock molecule")
        shared["retro_fields"] = (target, stock, kind)
        verify = check("Check forward reactions", True)
        strict = check("Require exact stereo", True)
        variants = check("Allow extra final stereo", False)
        variants.tooltip = "Allow a more specific final stereoisomer, never a conflicting configuration. Keep Require exact stereo on for strict intermediates."
        protect = check("Try protection", True)
        avoid_minor = check("Skip disfavored steps", False)
        prefer = check("Prefer fewer competing steps", False)
        replay = check("Review competing products", False)
        exclude = text("Exclude templates · separate with ;", "")
        exclude.placeholder = "e.g. esterification; ester aminolysis"
        allowed = field(w.SelectMultiple, "Allowed reagents", options=sorted(_profiles), rows=5)
        start = text("Required start")
        via = text("Make intermediate")
        final = field(w.Combobox, "Last template", options=sorted(reaction_registry))
        diverse = check("Diversify final cuts")
        start.placeholder = "Optional SMILES · added to stock for this search"
        restriction = shell.details("Starting material & available reagents", [
            note("Select one or more profiles to require a matching prediction at every step. "
                 "Ctrl/Cmd-click to deselect. Empty means unrestricted. Solvents and workups are assumed."),
            start, structure_picker(start), allowed, line(final, diverse),
            note("Optional: require an intermediate to be made and consumed. Remove it from stock."),
            via, structure_picker(via),
        ])
        only = check("Only from stock", False)
        carbon = check("Trace all target carbon to stock", False)
        first_match = check("Stop at first exact stock match", False)
        assist = check("Use local AI suggestions · exact replay required")
        method = select("Search order", ["guided", "astar", "breadth", "learned", "hybrid", "bidirectional"])
        ranking = select("Route priority", ["balanced", "shortest", "minimal protection", "stock carbon", "convergent"])
        ahead = field(w.IntSlider, "Forward levels", min=0, max=2, value=1)
        strategy = w.VBox([line(method, ahead, carbon, assist), line(exclude, avoid_minor, first_match),
                           line(ranking, prefer, replay)])
        count = field(w.IntSlider, "Routes to show", min=1, max=15, value=5)
        drawings = check("Draw routes", True)
        from ._retro_examples import _levels
        presets = {name: item for group in _levels.values() for name, item in group.items()}
        level = select("Example level", ["All examples", *_levels])
        level.layout.width = "250px"
        preset = select("Example", list(presets))
        load = button("Load route example", "refresh")
        preview = w.HTML()

        def describe_example():
            if preset.value not in presets:
                return
            item = presets[preset.value]
            category = next(k for k, group in _levels.items() if preset.value in group)
            preview.value = (
                f"<b>{category}</b> · up to {item.steps} step{'s' if item.steps != 1 else ''} · "
                f"{len(preset.options)} examples in this list. Load to open Compare routes."
                f"<details><summary>Show hint</summary>{escape(item.hint)}</details>"
            )

        def filter_examples():
            preset.options = list(_levels.get(level.value, presets))
            describe_example()

        listen(level, filter_examples)
        listen(preset, describe_example)
        describe_example()

        def load_example(_):
            item = presets[preset.value]
            kind.value = "Compare routes"
            start.value = ""
            via.value = final.value = ""
            diverse.value, allowed.value = item.diverse, item.profiles
            target.value, stock.value, depth.value = item.target, item.stock, item.steps
            limit.value, count.value = (40, 2) if item.steps >= 5 else (30, 5)
            only.value = strict.value = protect.value = drawings.value = True
            first_match.value = False
            method.value, ahead.value, carbon.value = "guided", item.ahead, item.trace
            variants.value = assist.value = False
            avoid_minor.value, exclude.value = False, item.exclude
            replay.value, prefer.value = item.trace or item.prefer, item.prefer
            ranking.value = "balanced"

        load.on_click(load_example)
        examples = w.VBox([line(level, preset, load), preview])
        def open_scheme(payload):
            first_match.value = False
            start.value, allowed.value = "", ()
            via.value = final.value = ""
            diverse.value = False
            molecule, inventory = payload
            kind.value = "Compare routes"
            target.value, stock.value = molecule, "; ".join(inventory)
            only.value = strict.value = carbon.value = replay.value = True
            variants.value = assist.value = False
            exclude.value = ""
        shared["open_scheme"] = open_scheme
        switches = line(strict, variants, protect, only, drawings)
        advanced = shell.details("Search limits & strategy", [limit, count, strategy])

        def calculate():
            name = compound(target)
            print("Target:", name)
            display(Draw.MolToImage(molecule(name), size=(300, 180)))
            if kind.value == skeletons:
                value = plan_retrosynthesis(
                    name, [s.strip() for s in stock.value.split(";") if s.strip()],
                    max_steps=1, protection=False, show=False,
                )
                shared["result"] = ui.last_result = value
                indexed = Chem.MolFromSmiles(value["target"])
                for atom in indexed.GetAtoms():
                    atom.SetProp("atomNote", str(atom.GetIdx()))
                display(Draw.MolToImage(indexed, size=(420, 230)))
                display(value["skeletons"])
                print("Carbon graphs ignore bond order and heteroatoms. Only exact structures count as stock.")
                print("Cuts use zero-based forward product indices. Check stereo before using a proposal.")
                display(value["disconnections"])
                return f"{len(value['disconnections'])} one-step proposals"
            if kind.value == ai:
                from ._retro_extras import _ai_routes

                inventory = [v.strip() for v in stock.value.split(";") if v.strip()]
                value = _ai_routes(Chem.MolToSmiles(molecule(name)), count.value, inventory or None)
                shared["result"] = ui.last_result = value
                if value.empty:
                    return "No ZINC-complete proposal returned within the search budget."
                display(value)
                return "AI proposals · unverified steps lack an exact toolkit replay. ZINC is a stock snapshot."
            if kind.value == "Compare routes":
                sources = [v.strip() for v in stock.value.split(";") if v.strip()]
                if start.value.strip():
                    sources.append(start.value.strip())
                value = plan_retrosynthesis(
                    name, sources, depth.value, limit.value, count.value, strict_stereo=strict.value,
                    required_start=start.value.strip() or None, reagents=allowed.value,
                    final_reaction=final.value.strip() or None, via=via.value.strip() or None,
                    diverse_cuts=diverse.value,
                    protection=protect.value, stock_only=only.value, show=drawings.value,
                    search=method.value, forward_depth=ahead.value, carbon_stock=carbon.value,
                    ai_assist=assist.value, first_match=first_match.value,
                    allow_target_variants=variants.value,
                    exclude=[rx.strip() for rx in exclude.value.split(";") if rx.strip()],
                    avoid_minor=avoid_minor.value,
                    prioritize_selectivity=prefer.value, review_competition=replay.value,
                    route_priority=ranking.value,
                )
                shared["result"] = ui.last_result = value
                _show_tool_value("plan_retrosynthesis", value)
                suffix = " · budget reached" if value["limited"] else ""
                if value["carbon_pruned"]:
                    suffix += f" · {value['carbon_pruned']} branches skipped by carbon tracing"
                return (f"{value['status']} · {value['found']} routes found, {len(value['routes'])} shown · "
                        f"{value['forward_expanded']} forward / {value['reverse_expanded']} reverse "
                        f"expansions · {value['meetings']} intersections{suffix}")
            if kind.value == "One step":
                options = retrosynthesis(name, check_forward=verify.value, return_details=True)
                if options:
                    display(_Catalogue(options))
                else:
                    print("No matching disconnections.")
                return
            tree = retrosynthesis_tree(
                name,
                depth=depth.value,
                max_nodes=limit.value,
                inventory=[v.strip() for v in stock.value.split(";") if v.strip()],
                check_forward=verify.value,
            )
            options = tree.nodes[tree.graph["root"]]["options"]
            print(len(tree), "structures ·", len(options), "first-step options")
            if options:
                display(
                    _Catalogue(options)[["forward_reaction", "precursors", "forward_status", "warnings"]]
                )

        def show_settings():
            compare = kind.value == "Compare routes"
            visible(stock, kind.value != "One step")
            visible(inventory, kind.value != "One step")
            visible(advanced, kind.value not in ("One step", skeletons))
            for control in (depth, limit):
                visible(control, kind.value not in ("One step", ai, skeletons))
            for control in (switches, strategy, restriction):
                visible(control, compare)
            visible(count, compare or kind.value == ai)
            visible(verify, not compare and kind.value not in (ai, skeletons))
            depth.max = 20 if compare else 4
            limit.max = 500 if compare else 100
            depth.description = "Total steps" if compare else "Depth"
            frame.run_button.description = {
                ai: "AI search", "Compare routes": "Compare routes", skeletons: "Analyse cuts"
            }.get(kind.value, "Build tree")

        def set_exact_target(smiles):
            kind.value = "Compare routes"
            target.value = smiles
            strict.value, variants.value = True, False

        def replan(smiles):
            start.value = smiles
            only.value = True
            restriction.selected_index = 0

        frame = panel(
            "Retrosynthesis",
            "Choose <b>Skeletons and cuts</b> to compare carbon graphs, or <b>Compare routes</b> for forward-checked plans. Separate stock with semicolons. Carbon tracing requires stock. Set forward levels to 0 for reverse search alone.",
            [kind, examples, target, editor, stock, inventory, restriction, depth, switches, advanced, verify],
            calculate,
            "Build tree",
            routes=lambda: kind.value == "Compare routes" and drawings.value,
            exact_target=set_exact_target,
            replan=replan,
        )
        listen(kind, show_settings)
        def require_stock():
            exact = first_match.value or method.value == "bidirectional"
            if carbon.value or exact:
                only.value = True
            only.disabled = carbon.value or exact
            if exact:
                strict.value, variants.value = True, False
            strict.disabled = variants.disabled = exact
            for control in (count, ranking, prefer, diverse):
                control.disabled = first_match.value

        listen(method, require_stock)
        listen(carbon, require_stock)
        listen(first_match, require_stock)
        for item in (target, stock, depth, limit, verify, strict, variants, protect, avoid_minor,
                     prefer, replay, exclude, only, carbon, assist, method, ranking, ahead, count, drawings, start, allowed,
                     via, final, diverse, first_match):
            listen(item, frame.clear_previous)
        show_settings()
        return frame

    def proton_plot(table, source):
        from ._aromatic_nmr import _ring_lines
        from ._spin_lab import _diastereotopic_sites
        from ._spectrum_plot import _plot_spectrum, _unplaced_note
        from ._spectra_workspace import _figure_html

        if "exchange_risk" in table and table.exchange_risk.any():
            display(HTML("Deuterium exchange may hide labile H. The plot omits flagged signals; "
                         "the table retains their structural counts and reference positions."))
            table = table[~table.exchange_risk]
        rows = list(table.dropna(subset=["ppm"]).itertuples())
        peaks = [(r.ppm, r.H, r.splitting) for r in rows]
        sites = {i: r.environment for i, r in enumerate(rows) if r.splitting == "exchange"}
        resolved = {i: r.resolved_J_Hz for i, r in enumerate(rows) if getattr(r, "resolved_J_Hz", ())}
        if missing := _unplaced_note(table, "H"):
            display(HTML(missing))
        if peaks:
            note = ("Illustrative shifts use rules or the selected local estimates. "
                    "NH and OH shifts depend strongly on solvent, "
                    "concentration and hydrogen bonding.")
            mol = molecule(source)
            lines = [] if resolved else _ring_lines(mol, rows, 400)
            if any(" · face " in r.environment for r in rows):
                note += (" Face A/B are distinct environments with shared possible atom indices. "
                         "The model does not assign which is farther downfield.")
            if pairs := _diastereotopic_sites(mol):
                note += (f" Diastereotopic CH₂ at atom indices {', '.join(map(str, pairs))}: "
                         "use Coupled CH₂ with assigned shifts and J values to simulate the pair.")
            if lines:
                note += (" The second-order trace models supported rings independently, with "
                         "estimated shifts and couplings. It excludes coupling to other groups.")
            if sites:
                note += " Exchangeable H is shown as one illustrative broad peak; its position and width vary."
            window = None
            if len({r.ppm for r in rows}) < len(rows):
                note += " Overlapping estimates do not imply equivalent protons or identical measured shifts."
                if len({r.ppm for r in rows}) == 1:
                    window = max(r.ppm_range[1] for r in rows), min(r.ppm_range[0] for r in rows)
            fig = _plot_spectrum("1H", peaks, exchange_sites=sites, resolved_j=resolved,
                                 window=window, aromatic_lines=lines)
            display(HTML(note + _figure_html(fig)))

    def spectra():
        from ._spectra_workspace import _workbench

        # Convenience for a local checkout, including notebooks run from examples/.
        data = next((p / "test problems + data" / "Spectra" for p in
                     (Path.cwd(), Path.cwd().parent, Path(__file__).resolve().parents[2])
                     if (p / "test problems + data" / "Spectra").is_dir()), None)

        def local_file(control, label, filename):
            if not data or not (data / filename).is_file():
                return line(control)
            load = button(label, "folder-open")
            load.on_click(lambda _: setattr(control, "value", str(data / filename)))
            return line(control, load)

        from ._shift_v2 import _SOLVENTS
        medium = select("Prediction solvent", ["Unspecified", *_SOLVENTS])
        model_path = text("Proton model JSON")
        load_model = local_file(model_path, "Load NH/OH model", "shift-model-v2-exchange.json")
        if data and (data / "shift-model-v2-neighbors.json").is_file():
            neighbors = button("Load neighbor model", "folder-open")
            neighbors.on_click(lambda _: setattr(model_path, "value", str(data / "shift-model-v2-neighbors.json")))
            load_model.children += (neighbors,)

        def proton_table(s):
            return predict_h_nmr(s, solvent=medium.value if medium.index else "",
                                 shift_model=model_path.value.strip())

        def nmr_view(s, hydrogen):
            display(hydrogen_nmr(s) if hydrogen else carbon_nmr(s))
            if not hydrogen:
                from ._spectrum_plot import _plot_spectrum, _unplaced_note
                from ._spectra_workspace import _figure_html

                table = predict_c_nmr(s)
                if missing := _unplaced_note(table, "C"):
                    display(HTML(missing))
                peaks = [(r.ppm, 1) for r in table.dropna(subset=["ppm"]).itertuples()]
                if peaks:
                    display(HTML("Illustrative proton-decoupled ¹³C midpoints. Equal heights are not "
                                 "integrals. Overlapping estimates can share a line; see the table."
                                 + _figure_html(_plot_spectrum("13C", peaks))))
                return table
            table = proton_table(s)
            proton_plot(table, s)
            return table

        prediction = analysis(
            "Spectroscopy",
            "For ¹H shifts, choose a solvent and optionally a local V2 JSON. Blank uses built-in rules.",
            "CCOC(C)=O",
            {
                "¹H NMR · drawing + shifts": lambda s: nmr_view(s, True),
                "¹H environments · drawing": hydrogen_nmr,
                "¹H predicted shifts": proton_table,
                "¹³C NMR · drawing + shifts": lambda s: nmr_view(s, False),
                "¹³C environments · drawing": carbon_nmr,
                "¹³C predicted shifts": predict_c_nmr,
                "Halogen isotope pattern": halogen_pattern,
                "DEPT-45": lambda s: dept_spectrum(s, 45),
                "DEPT-90": lambda s: dept_spectrum(s, 90),
                "DEPT-135": dept_spectrum,
                "COSY": cosy,
                "HSQC": hsqc,
                "HMBC": hmbc,
                "IR spectrum": ir_spectrum,
                "Mass spectrum · common ions": mass_spec,
                "Isotope pattern": isotope_pattern,
            },
            proton_controls=(medium, load_model),
        )
        listen(medium, prediction.clear_previous)
        listen(model_path, prediction.clear_previous)
        shifts = [field(w.FloatText, f"δ {label} (ppm)", value=x)
                  for label, x in zip("ABX", (3.68, 3.76, 3.01))]
        js = [field(w.FloatText, f"J {label} (Hz)", value=x)
              for label, x in zip(("AB", "AX", "BX"), (-11.5, 6.4, 4.9))]
        freq = field(w.BoundedIntText, "Field (MHz)", min=1, max=10000, value=400)
        width = field(w.BoundedFloatText, "FWHM (Hz)", min=.1, max=10, value=.7)
        defaults = [(item, item.value) for item in (*shifts, *js, freq, width)]
        fitted = text("GISSMO XML (optional)")
        defaults.append((fitted, ""))

        def reset_fragment():
            for item, value in defaults:
                item.value = value

        def simulate():
            from ._spin_lab import _abx_plot
            from ._spectra_workspace import _figure_html

            if fitted.value.strip():
                from ._spin_lab import _gissmo, _spin_plot
                label, ppm, pairs = _gissmo(fitted.value.strip())
                print(f"GISSMO fitted model: {label}. Replaces A/B/X and J fields. Not a measured trace.")
                print("Shifts (ppm):", ppm, "· J (zero-based pair, Hz):", pairs)
                figure = _spin_plot(ppm, pairs, freq.value, width.value, "GISSMO fit")
                display(HTML(_figure_html(figure)))
                return
            ppm = [item.value for item in shifts]
            hz = [item.value for item in js]
            figure = _abx_plot(ppm, hz, freq.value, width.value)
            print(f"δ A, B, X (ppm): {ppm} · J AB, AX, BX (Hz): {hz}")
            print(f"Field: {freq.value} MHz · FWHM: {width.value:g} Hz")
            print("Illustrative three-spin fragment only. Dotted lines mark input shifts.")
            display(HTML(_figure_html(figure)))

        coupled = panel(
            "Coupled CH₂",
            "A and B are two hydrogens on one carbon. X is a neighboring CH proton. "
            "Enter assigned shifts and signed couplings. The example assumes negative geminal J "
            "and positive vicinal J. Try 100 and 600 MHz. Other partners are omitted.",
            [line(*shifts), line(*js), line(freq, width),
             local_file(fitted, "Load fitted ethanol", "GISSMO/ethanol.xml"),
             note("Optional: a local GISSMO XML file replaces the fragment inputs. "
                  "Use a single proton matrix with up to 8 spins.")], simulate, "Simulate fragment",
            reset_inputs=reset_fragment,
        )
        for item, _ in defaults:
            listen(item, coupled.clear_previous)
        query = text("Compound name or CID", "Ethanol")
        choice = select("Numeric spectrum", [])
        overlay = check("Compare 1D NMR with prediction")
        model = text("Local shift model (optional)")
        row = field(w.BoundedIntText, "Highlight NMR row (0 = off)", value=0, min=0, max=1000)

        def reset_lookup():
            query.value = "Ethanol"
            choice.options = ()
            overlay.value = False
            model.value = ""
            row.value = 0

        def fetch_peaks():
            from ._pubchem_spectra import _fetch_spectra, _peak_figure, _resolve_cid
            from ._spectra_workspace import _figure_html

            cid = _resolve_cid(query.value)
            entries = _fetch_spectra(cid)
            if not entries:
                raise ValueError(f"No supported numeric peak lists for CID {cid}. Links or images may still exist.")
            if not choice.options:
                choice.options = [(f"{i + 1}. " + " · ".join(filter(None, (
                    entry["experiment"] or entry["technique"], entry["solvent"],
                    entry["frequency"], entry["source_id"]))), i) for i, entry in enumerate(entries)]
                choice.index = 0
            entry = entries[choice.value]
            print(f"{entry['compound']} · CID {entry['cid']} · {entry['technique']}")
            for key in ("source", "source_id", "url", "license_url", "experiment", "instrument",
                        "solvent", "frequency", "ph", "ionization"):
                if entry[key]:
                    print(f"{key}: {entry[key]}")
            print("Reported peak list, not a continuous trace. Intensities are not proton counts.")
            display(HTML(_figure_html(_peak_figure(entry))))
            display(pd.DataFrame(entry["peaks"], columns=entry["axes"]))
            if overlay.value and entry["axes"][0] == "ppm":
                from ._pubchem_spectra import _cid_structure
                from ._overlay import _show_overlay
                kind = entry["technique"].split()[0]
                return _show_overlay(molecule(_cid_structure(cid)), kind, [p[0] for p in entry["peaks"]],
                                     .5 if kind == "1H" else 10, model.value.strip(), row.value,
                                     linked=True)

        lookup = panel("PubChem spectra",
                       "Online · Enter a name (Ethanol) or CID (702) and click Fetch and plot. Choose another record and click "
                       "again to compare conditions. Only numeric NMR and MS lists are shown.",
                       [line(query, choice), overlay, local_file(model, "Use local model", "shift-model.json"), row], fetch_peaks,
                       "Fetch and plot", reset_inputs=reset_lookup)
        listen(query, lambda: setattr(choice, "options", ()))
        for item in (query, choice, overlay, model, row):
            listen(item, lookup.clear_previous)

        target = text("Compare molecule", "CCO")
        method = select("Method", ["1H", "13C", "IR", "EI"])
        positions = text("Observed positions", "1.17, 3.64")
        tolerance = field(w.FloatText, "Match tolerance", value=.5)
        local = text("Shift model JSON")
        solvent = select("Shift estimates", ["Rules / V1", "V2 pooled", *_SOLVENTS])
        model_line = local_file(local, "Load shift estimates", "shift-model.json")
        if len(model_line.children) > 1:
            model_line.children[1].on_click(lambda _: setattr(solvent, "index", 0))
        for filename, label in (("shift-model-v2.json", "Load V2 model"),
                                ("shift-model-v2-shell.json", "Load extended V2"),
                                ("shift-model-v2-paths.json", "Load path model"),
                                ("shift-model-v2-exchange.json", "Load exchange model"),
                                ("shift-model-v2-neighbors.json", "Load neighbor estimates")):
            if not data or not (data / filename).is_file():
                continue
            load_v2 = button(label, "folder-open")

            def set_v2(_, path=data / filename):
                local.value = str(path)
                if solvent.index == 0:
                    solvent.index = 1

            load_v2.on_click(set_v2)
            model_line.children += (load_v2,)
        model_line = w.VBox([model_line, solvent, note(
            "Choose a solvent for ¹H rules or a V2 model. Unsupported sites use pooled estimates or rules.")])
        jcamp = text("IR or EI JCAMP file")
        visible(jcamp, False)
        focus = field(w.BoundedIntText, "Highlight row", value=0, min=0, max=1000)

        def change_method():
            positions.value = ""
            jcamp.value = ""
            visible(jcamp, method.value in ("IR", "EI"))
            visible(model_line, method.value in ("1H", "13C"))
            visible(focus, method.value in ("1H", "13C"))
            focus.value = 0
            tolerance.value = {"1H": .5, "13C": 10, "IR": 30, "EI": .5}[method.value]

        def reset_overlay():
            target.value = "CCO"
            method.value = "1H"
            change_method()
            positions.value = "1.17, 3.64"
            local.value = ""
            solvent.index = 0

        def compare_positions():
            from ._overlay import _show_overlay
            values = [float(x) for x in positions.value.replace(",", " ").split()]
            return _show_overlay(molecule(compound(target)), method.value, values, tolerance.value,
                                 local.value.strip(), focus.value, jcamp.value.strip(), linked=True,
                                 solvent=None if solvent.index == 0 else "" if solvent.index == 1 else solvent.value)

        compare = panel("Overlay", "Enter shift centres (ppm), IR bands (cm⁻¹) or EI peaks (m/z), "
                        "separated by commas. Leave blank to predict only. For NMR, select an atom or "
                        "predicted line below the table to see linked signals, or enter a table row "
                        "and rerun to highlight its atoms. Set 0 to clear.",
                        [line(target, method), structure_picker(target), line(positions, tolerance),
                         model_line, line(focus, jcamp)], compare_positions, "Compare positions", reset_inputs=reset_overlay)
        listen(method, change_method)
        for item in (target, method, positions, tolerance, local, solvent, focus, jcamp):
            listen(item, compare.clear_previous)
        lab = _workbench(w, field, text, select, button, line, check, shared, ui, prediction, coupled, lookup)
        lab.children = (*lab.children, compare, shared["image_panel"])
        lab.set_title(len(lab.children)-2, "Overlay")
        lab.set_title(len(lab.children)-1, "Read image")

        def overlay_positions(kind, values):
            method.value = kind
            jcamp.value = ""
            focus.value = 0
            positions.value = ", ".join(f"{x:g}" for x in values)
            lab.selected_index = lab.titles.index("Overlay")

        shared["overlay_positions"] = overlay_positions

        def inspect_product(smiles):
            target.value = smiles
            positions.value = ""
            jcamp.value = ""
            focus.value = 0
            lab.selected_index = lab.titles.index("Overlay")
            compare.run_button.click()

        shared["inspect_product"] = inspect_product
        return lab

    def studio(label, base, factory):
        toggle = w.ToggleButton(description=label, icon="pencil", layout=w.Layout(width="220px"))
        body = w.VBox()

        def switch(change):
            if change.new and not body.children:
                body.children = (factory(w, shared),)
            visible(body, change.new)
            visible(base, not change.new)

        toggle.observe(switch, "value")
        return w.VBox([toggle, body, base])

    def stereo():
        from .carbohydrates import fischer_projection
        from ._stereo_studio import _show_atom_indices, _stereo_studio

        def rs(s):
            data = assign_rs(s)
            if not data:
                print("No tetrahedral stereocentres detected.")
            for i, r in data.items():
                print(f"Atom {i} · {r['configuration']} · {r['sense']}")
                display(r["ligands"])

        def preview(name, analyze):
            # Fischer draws its own index map; named sugars use conventional C1, C2, ...
            if analyze is not fischer_projection:
                _show_atom_indices(molecule(name), hydrogens=analyze in (
                    rs, chair_analysis, axial_equatorial, steric_interactions))

        base = analysis(
            "Stereochemistry",
            "Match atom numbers in the results to the drawing. Indices start at 0, "
            "and priority 1 means highest priority. Use isomeric SMILES for R/S or E/Z. "
            "For a custom Fischer backbone, "
            "choose fischer_projection in Index. Try CC1CCCCC1 for chair analysis.",
            "C[C@H](O)CC",
            {
                "Chirality": chirality,
                "R/S priorities": rs,
                "Fischer projection": fischer_projection,
                "E/Z assignment": assign_ez,
                "Stereoisomers": stereoisomers,
                "Mirror image": mirror_image,
                "Meso check": meso_check,
                "Chair flip · py3Dmol": chair_flip,
                "Conformer energies": conformations,
                "Chair analysis": chair_analysis,
                "Axial / equatorial": axial_equatorial,
                "Conformer populations": conformer_population,
                "Steric contacts": steric_interactions,
            },
            preview=preview,
        )

        return studio("Stereo studio", base, _stereo_studio)

    def quantum():
        return analysis(
            "Quantum chemistry",
            "Hückel and partial charges run offline. Ab initio calculations can take several minutes.",
            "c1ccccc1",
            {
                "Hückel diagram": huckel,
                "Partial charges": partial_charges,
                "Dipole moment · D": dipole_moment,
                "Orbital diagram · PySCF": orbital_diagram,
                "Molecular orbitals · PySCF + py3Dmol": molecular_orbitals,
                "Electrostatic surface · py3Dmol": electrostatic_surface,
                "Fukui indices · PySCF": fukui,
                "Reactivity · PySCF": chemical_reactivity,
                "Solvent energies · PySCF": solvent_energy,
                "Vibrations · PySCF": vibrational_frequencies,
            },
        )

    def lab():
        # Each calculator owns its fields; changing workflows preserves unfinished entries.
        kind = select(
            "Calculation",
            ["Reaction yield", "Overall yield", "Solution", "Dilution", "Recovery", "Purity correction"],
        )
        entries = w.VBox()
        rows = field(w.Textarea, "Reactants", value="CCO, 4.6, 1\nCC(=O)O, 9, 1")
        prod = text("Product", "CCOC(C)=O")
        actual = text("Actual mass · g (optional)", "6.2")
        coeff = field(w.FloatText, "Product coefficient", value=1.0)
        yields = text("Step yields · %", "85, 92, 76, 88")
        solute = text("Solute", "CCO")
        mass = text("Mass · g")
        vol = text("Volume · mL", "100")
        conc = text("Concentration · mol/L", "0.1")
        fields = {
            "Reaction yield": [
                note("One reactant per line: SMILES, mass in grams, coefficient."),
                rows,
                prod,
                coeff,
                actual,
            ],
            "Overall yield": [yields],
            "Solution": [note("Leave the unknown quantity blank."), solute, mass, vol, conc],
        }
        for k, values in {
            "Dilution": [("Stock · M", 1), ("Final · M", 0.1), ("Final volume · mL", 100)],
            "Recovery": [("Initial · g", 5), ("Recovered · g", 4.2)],
            "Purity correction": [("Pure mass · g", 5), ("Purity · %", 95)],
        }.items():
            fields[k] = [field(w.FloatText, label, value=v) for label, v in values]

        def update():
            entries.children = tuple(fields[kind.value])

        listen(kind, update)
        update()

        def number(x):
            return float(x.value) if x.value.strip() else None

        def calculate():
            k = kind.value
            print(k)
            if k == "Reaction yield":
                inputs = []
                for row in rows.value.splitlines():
                    if not row.strip():
                        continue
                    parts = row.rsplit(",", 2)
                    if len(parts) != 3:
                        raise ValueError("Use three comma-separated fields per reactant.")
                    inputs.append((parts[0].strip(), float(parts[1]), float(parts[2])))
                t, r = reaction_table(inputs, compound(prod), coeff.value, number(actual))
                print("Product:", prod.value)
                display(t, pd.DataFrame([r]).drop(columns="moles"))
            elif k == "Overall yield":
                print(f"Overall: {overall_yield([float(s) for s in yields.value.split(',')]):.2f}%")
            elif k == "Solution":
                print(solute.value)
                display(
                    pd.DataFrame(
                        [
                            solution_calculator(
                                compound(solute),
                                mass_g=number(mass),
                                volume_mL=number(vol),
                                molarity=number(conc),
                            )
                        ]
                    )
                )
            else:
                values = [v.value for v in fields[k]]
                if k == "Dilution":
                    display(pd.DataFrame([dilution(*values)]))
                elif k == "Recovery":
                    print(f"Recovered: {recovery(*values):.2f}%")
                else:
                    print(f"Sample required: {purity_correction(*values):.4g} g")

        frame = panel(
            "Laboratory",
            "Enter measured quantities in the indicated units.",
            [kind, entries],
            calculate,
            "Calculate",
        )
        listen(kind, frame.input_changed)
        for group in fields.values():
            for control in group:
                if isinstance(control, (w.Text, w.Textarea, w.FloatText)):
                    listen(control, frame.input_changed)
        return frame

    def practice(initial="Products", count=3, seed=None):
        from io import BytesIO

        quizzes = {
            "Products": synthesis_quiz,
            "CHMC42": course_quiz,
            "Organic chemistry": organic_quiz,
            "Spectroscopy": spectroscopy_quiz,
            "Stereochemistry": stereochemistry_quiz,
            "Mechanisms": mechanism_quiz,
            "Functional groups": functional_group_quiz,
        }
        topic = select("Topic", list(quizzes), initial)
        picture = w.Image(format="png", layout=w.Layout(width="350px", max_width="100%"))
        total = field(w.BoundedIntText, "Questions", min=1, max=max(100, count), value=count)
        prompt = w.HTML()
        choices = w.RadioButtons(layout=w.Layout(width="100%"))
        feedback = w.HTML()
        submit = button("Check answer", "check", True)
        next_q = button("Next question", "arrow-right")
        reset = button("Restart", "undo")

        def show_question():
            card = deck.iloc[index]
            visible(picture, topic.value in ("Organic chemistry", "Functional groups"))
            if topic.value in ("Organic chemistry", "Functional groups"):
                organic_card = topic.value == "Organic chemistry"
                mol = molecule(card.structure if organic_card else card.question.split(" · ")[0])
                sites = (
                    []
                    if organic_card
                    else list(mol.GetSubstructMatch(Chem.MolFromSmarts(card.explanation)))
                )
                image = BytesIO()
                Draw.MolToImage(mol, size=(350, 220), highlightAtoms=sites).save(image, "PNG")
                picture.value = image.getvalue()
            prompt.value = f"<b>{index+1} / {len(deck)}</b> &nbsp; {escape(card.question)}"
            choices.options = card.choices
            choices.index = None
            choices.disabled = False
            submit.disabled = False
            next_q.disabled = True
            feedback.value = f"Score: {score} / {index}"

        def restart(*_):
            nonlocal deck, index, score
            deck = quizzes[topic.value](total.value, interactive=False, seed=seed)
            index = score = 0
            show_question()

        def grade(_):
            nonlocal score
            if submit.disabled:
                return
            if choices.value is None:
                feedback.value = "Select an answer first."
                return
            card = deck.iloc[index]
            ok = choices.value == card.answer
            score += int(ok)
            verdict = "Correct!" if ok else "Answer: " + escape(card.answer)
            feedback.value = f"<b>{verdict}</b> {escape(card.explanation)}<br>Score: {score} / {index+1}"
            choices.disabled = submit.disabled = True
            next_q.disabled = index + 1 >= len(deck)
            if next_q.disabled:
                feedback.value += " · Round complete. Restart for another round."

        def advance(_):
            nonlocal index
            if not next_q.disabled:
                index += 1
                show_question()

        deck = None
        index = score = 0
        submit.on_click(grade)
        next_q.on_click(advance)
        reset.on_click(restart)
        listen(topic, restart)
        listen(total, restart)
        restart()
        def snapshot():
            from base64 import b64encode

            image = ""
            if picture.layout.display != "none" and picture.value:
                image = f'<img alt="Quiz structure" src="data:image/png;base64,{b64encode(picture.value).decode()}">'
            options = "".join(
                f"<li>{escape(option)}{' (selected)' if option == choices.value else ''}</li>"
                for option in choices.options
            )
            return (f'<section class="widget-snapshot"><h2>{escape(topic.value)}</h2>'
                    f'{prompt.value}{image}<ul>{options}</ul>{feedback.value}</section>')

        widget = w.VBox([topic, total, prompt, picture, choices, line(submit, next_q, reset), feedback])
        widget._report_html = snapshot
        return widget

    def directory(course_mode=None):
        lessons = _course_lessons.get(course_mode)
        chapter = select("Course topic", list(lessons or _course_topics))
        exercise = select("Example", [])
        exercise.layout.width = "650px"
        answer = w.HTML()
        options = {
            ("haworth_projection", "anomer"): ["alpha", "beta"],
            **{(fn, "ring"): ["auto", "furanose", "pyranose"]
               for fn in ("haworth_projection", "compare_anomers", "carbohydrate")},
            ("plan_retrosynthesis", "search"): ["guided", "astar", "breadth", "learned", "hybrid", "bidirectional"],
            ("plan_retrosynthesis", "route_priority"): ["balanced", "shortest", "minimal protection", "stock carbon", "convergent"],
            ("predict_reaction","reagent"):list(_profiles),
            ("generate_mechanism", "reagent"): list(dict.fromkeys((*_donors, *_surface_keys, *_profiles))),
            ("pericyclic_rules", "family"): ["electrocyclic", "cycloaddition", "sigmatropic"],
            ("pericyclic_rules", "mode"): ["thermal", "photochemical"],
            ("chair_reduction", "hydride"): ["small", "bulky"],
            ("radical_sites", "halogen"): ["Br", "Cl"],
            ("acyclic_addition", "model"): ["Felkin-Anh", "Cram", "chelation"],
            ("aldol_geometry", "enolate"): ["E", "Z"],
            ("aldol_geometry", "transition"): ["chair", "open"],
            ("protection_review", "trigger"): ["acid", "base", "fluoride", "hydrogenolysis"],
            ("metal_cycle", "cycle"): ["Suzuki", "Heck", "Negishi", "Kumada", "Sonogashira", "Stille"],
            ("lab_review", "topic"): [
                "all",
                "reflux",
                "distillation",
                "recrystallization",
                "extraction",
                "TLC",
                "literature",
                "notebook",
                "written",
                "oral",
            ],
            ("mechanism", "reaction"): list(mechanism_library),
        }
        flow_examples = {
            "SN2": "CCBr.[OH-]",
            "carbonyl addition": "CC=O.[C-]#N",
            "Diels-Alder": "C=CC=C.C=C",
            "Claisen": "C=COCC=C",
            "Cope": "C=CCCC=C",
            "radical initiation": "BrBr",
            "radical abstraction": "CC[H].[Br]",
        }
        options["mechanism_arrows", "process"] = list(flow_examples)
        if course_mode:
            options["course_reaction", "reaction"] = list(_course_pairs)

        search = text("Search")
        topic = select("Category", ["All"] + sorted(set(tool_index()["category"])))
        examples = check("Show examples", True)
        clear = button("Clear", "undo")
        table = w.HTML()
        tool = select("Function", [])
        fields = w.VBox()
        description = w.HTML()
        example = w.HTML()
        reload = button("Restore example", "refresh")
        editors = {}
        import organic_chemistry_toolkit as api

        functions = {n: getattr(api, n) for n in _tool_examples}

        def selected_function():
            if lessons:
                return lessons[chapter.value][exercise.index][0] if exercise.index is not None else None
            return tool.value

        def populate(*_):
            editors.clear()
            name = selected_function()
            fields.children = ()
            description.value = example.value = ""
            if not name:
                return
            fn = functions[name]
            signature = inspect.signature(fn)
            if lessons:
                _, prompt, explanation, kwargs = lessons[chapter.value][exercise.index]
                bound = signature.bind(**kwargs)
                bound.apply_defaults()
                values = bound.arguments
                code = "import organic_chemistry_toolkit as octk\n" + f"octk.{name}(" + ", ".join(
                    f"{key}={value!r}" for key, value in kwargs.items()
                ) + ")"
                answer.value = (
                    "<details><summary>Check your reasoning · original example</summary>"
                    f"<b>{escape(prompt)}</b><p>{escape(explanation)}</p></details>"
                )
            else:
                values = _tool_defaults(name, fn)
                code = _tool_examples[name][1]
            if course_mode and name == "course_reaction" and chapter.value.startswith("34"):
                values["reaction"] = "thermal 4pi closure"
            help_text = escape(inspect.getdoc(fn) or "").replace("\n", "<br>")
            example.value = (
                '<details><summary>Python example</summary><pre style="white-space:pre-wrap">'
                + escape(code)
                + "</pre></details>"
            )
            hints = []
            if name == "solve_synthesis_puzzle":
                hints.append("Use '?' for a blank. Try ['CC=O', 'CCO'] with ['?'] and choices ['NaBH4', 'LiAlH4']. Clear choices with [] to search reagent profiles.")
            if name == "plan_retrosynthesis":
                hints.append("Enter inventory as a list, e.g. ['CC=O', 'CCO'], or [] to suggest starting materials. For guided examples use Retro → Compare routes.")
            if "G" in values or "graph" in values:
                hints.append(
                    "Use @demo_graph for the sample, @graph for the last forward network, or @G for your own notebook variable. Use @path for the saved route."
                )
                if shared["graph"] is not None:
                    g = shared["graph"]
                    values["G" if "G" in values else "graph"] = "@graph"
                    if "starting" in values:
                        values["starting"] = g.graph["start"]
                        values["target"] = (
                            g.graph.get("target") if g.graph.get("target") in g else list(g)[-1]
                        )
                    if "path" in values:
                        if shared["path"]:
                            values["path"] = "@path"
                        else:
                            values["graph"] = "@demo_graph"
            if name == "uncertainty":
                hints.append(
                    "Function: ratio, sum, difference, product or @your_function for a callable defined in the notebook."
                )
            if name == "pubchem_section":
                hints.append("Data: enter a compound name, a PubChem record dictionary, or @your_data.")
            if name == "export_selected_cells":
                hints.append(
                    "Save the notebook first. Use either tags or cells; set the other to None. The output is written to the indicated HTML file."
                )
            if name in _quiz_topics:
                hints.append("Interactive starts a widget quiz. Uncheck it for an answer table.")
            if name in ("reaction_network", "plan_synthesis"):
                hints.append("This run stores @graph. The planner also stores @path when successful.")
            if name == "find_synthesis":
                hints.append("A successful run saves @path for synthesis_route_table.")
            if name in ("hydrogen_nmr", "carbon_nmr"):
                hints.append("For the drawing together with a shift table, use the Spectra tab.")
            if name in (
                "quantum_molecule",
                "molecular_orbitals",
                "vibrational_frequencies",
                "fukui",
                "chemical_reactivity",
                "solvent_energy",
                "orbital_diagram",
            ):
                hints.append("Requires PySCF. Some calculations may take several minutes.")
            if any(isinstance(x, (list, tuple, dict)) for x in values.values()):
                hints.append(
                    "Use the brackets and quotes shown in the editable examples. A blank optional field uses the function default."
                )
            if name == "solve_spectra":
                hints.append("For selected EI fragments use ei_mz=[31, 45]. Supported cleavages break ties only.")
                hints.append("Enter (ppm, splitting, H count) triples, carbon ppm and IR cm⁻¹. Clear unused lists. Try C8H10O with [(7.2,'m',5),(4.15,'exchange',1),(3.7,'t',2),(2.7,'t',2)]. Check scope for the assumed ring system.")
                hints.append("Use formula None for a mixed shortlist. Cross-peaks use input order from 1, e.g. [('HSQC',1,1)]. For guided editing open Spectra → Compare unknowns.")
            if name in ("solve_spectra", "ir_compare"):
                hints.append("Only enter inspected absent patterns, e.g. ['terminal_alkene'] or ['aromatic'].")
            if name == "aromaticity":
                hints.append("Draw or recall → Use drawing preserves the current sketch. Pasting SMILES generates a new layout.")
            if name == "predict_h_nmr":
                hints.append(r"Uncheck equal_j. Try CC(=O)SC/C=C\O with couplings [(4,5,8),(5,6,6),(6,7,6)] for a resolved OH signal. Numbers are zero-based atom indices and J in Hz.")
            if name in ("predict_reaction", "generate_mechanism"):
                hints.append(
                    "Changing reagent loads a matching example. Then edit the substrate, solvent and temperature (°C)."
                )
            if name in ("predict_reaction", "generate_mechanism", "reaction_outcomes"):
                hints.append("Ketone reductions: try CCC(C)=O with enumerate_faces checked to compare Re and Si attack.")
            if name in ("reaction_outcomes", "explain_product"):
                hints.append("Aldol addition: enter CCC=O and second CC=O. Check enumerate_faces to compare syn and anti. For Claisen rearrangement try C=C(OCC)OC(C(C)C)C=C(C)C without a second input.")
            if name == "generate_mechanism":
                hints.append("Compare C=C(C)C with HBr and HBr/ROOR. A fishhook moves one electron. Try CC(C)C=C with HCl for a hydride shift.")
                hints.append("Leave path_number blank for all routes or enter a candidate number starting at 1.")
            description.value = (
                "<div style='line-height:1.5'><b>"
                + escape(name)
                + "</b> · "
                + help_text
                + "".join("<br><i>" + escape(h) + "</i>" for h in hints)
                + "</div>"
            )
            definitions = {key: f"{status} · {meaning}" for key, status, meaning in _parameters(name, fn)}
            if definitions:
                description.value += _help_html("What do these parameters mean?", definitions.items())
            for key, value in values.items():
                if (name, key) in options and (value in options[name, key] or value is None):
                    control = select(key, options[name, key], value)
                elif isinstance(value, bool):
                    control = check(key, value)
                elif isinstance(value, (list, tuple, dict)):
                    control = field(w.Textarea, key, value=repr(value), rows=2)
                else:
                    control = text(key, "" if value is None else str(value))
                    if value is None:
                        control.placeholder = "Optional · None"
                control.tooltip = key + " · " + definitions[key]
                editors[key] = control
            if name in ("predict_reaction", "generate_mechanism"):

                def load_reagent():
                    key = editors["reagent"].value
                    editors["substrate"].value = _profiles[key].example
                    if name == "generate_mechanism" and key == "Br2":
                        editors["substrate"].value = "OCCCC=C"
                    if name == "generate_mechanism" and key == "NaCN":
                        editors["substrate"].value = "C[C@@]12CCCC[C@H]1CC[C@@H]3[C@H]2O3"
                    if "second" in editors:
                        editors["second"].value = _partners.get(key, "")
                    editors["temperature"].value = ""
                    editors["solvent"].value = ""
                    if "path_number" in editors:
                        editors["path_number"].value = ""

                listen(editors["reagent"], load_reagent)
            if name == "mechanism_arrows":

                def set_flow():
                    editors["smiles"].value = flow_examples[editors["process"].value]
                    editors["site"].value = "1"

                listen(editors["process"], set_flow)
            if name == "course_reaction" and course_mode:

                def set_pair():
                    a, b = _course_pairs[editors["reaction"].value]
                    editors["name"].value = a
                    editors["second"].value = b or ""

                listen(editors["reaction"], set_pair)
                set_pair()
            widgets = []
            if name == "carbohydrate":
                from .carbohydrates import _LINKS, _monosaccharide_names, _named_sugar, _ring_forms

                entry, ring = editors["name"], editors["ring"]
                names = {s.lower(): s.title() for s in sorted([*_monosaccharide_names(), *_LINKS])}
                picker = select("Sugar", [*names.values(), "Custom input"],
                                names.get(entry.value.lower(), "Custom input"))

                def update_sugar():
                    key = entry.value.strip().lower()
                    picker.value = names.get(key, "Custom input")
                    forms = ("furanose", "pyranose")
                    if key in names:
                        forms = () if key in _LINKS else _ring_forms(_named_sugar(key)[0])
                    ring.options = ("auto", *forms)
                    ring.disabled = not forms

                def choose_sugar():
                    if picker.value == "Custom input":
                        if entry.value.strip().lower() in names:
                            entry.value = ""
                    elif entry.value.strip().lower() != picker.value.lower():
                        entry.value = picker.value

                update_sugar()
                listen(picker, choose_sugar)
                listen(entry, update_sugar)
                for control in (entry, ring):
                    listen(control, lambda: form.clear_previous())
                widgets.append(picker)
            if name == "fischer_projection":
                widgets.append(note("Enter a sugar or draw/paste a structure. Optional backbone: top to bottom "
                                    "using zero-based atom_indices, e.g. [3, 1, 2] for N[C@@H](C)C(=O)O. "
                                    "Horizontal bonds point toward you; vertical bonds point away."))
            for key, control in editors.items():
                widgets.append(control)
                if isinstance(control, w.Text) and key in {
                    "name", "smiles", "substrate", "second", "target", "structure", "start",
                    "reactant", "product", "molecule", "dienophile", "diene", "required_start",
                } and name not in ("dashboard", "pubchem_section"):
                    preserve = name == "aromaticity" and key == "name"
                    if preserve:
                        def discard_layout(change):
                            change.owner._aromatic_layout = None
                            form.clear_previous()

                        control.observe(discard_layout, "value")
                    widgets.append(structure_picker(control, layout_changed=(lambda: form.clear_previous()) if preserve else None))
            fields.children = tuple(widgets) or (note("No inputs required."),)

        def refresh():
            if lessons:
                cases = lessons[chapter.value]
                exercise.options = [case[1] for case in cases]
                exercise.index = 0
                populate()
                return
            if course_mode:
                tool.options = _course_topics[chapter.value]
                tool.index = 0
                populate()
                return
            rows = tool_index(
                search.value,
                category=None if topic.value == "All" else topic.value,
                examples=examples.value,
            )
            table.value = rows._repr_html_()
            names_here = rows["function"].tolist()
            selected = tool.value or requested or "hydrogen_nmr"
            tool.options = names_here
            if names_here:
                tool.value = selected if selected in names_here else names_here[0]
            if not names_here:
                populate()

        def reset(_):
            search.value = ""
            topic.value = "All"
            examples.value = True

        def execute():
            name = selected_function()
            if not name:
                raise ValueError("Clear the search and choose a function.")
            fn = functions[name]
            params = inspect.signature(fn).parameters
            args = {
                key: _tool_input(
                    "range" if name == "melting_range" else key,
                    control.value,
                    shared,
                    params[key].default,
                )
                for key, control in editors.items()
            }
            if name == "aromaticity" and getattr(editors["name"], "_aromatic_layout", None) is not None:
                args["name"] = editors["name"]._aromatic_layout
            if name == "pubchem_section" and isinstance(args["data"], str):
                args["data"] = compound_data(args["data"])[1]
            if lessons:
                print(f"{course_mode} · {chapter.value} · {exercise.value}")
            print(name)
            if name in _quiz_topics and args["interactive"]:
                value = practice(_quiz_topics[name], _syn_size(args["n"], "n", 1), args["seed"])
            else:
                value = fn(**args)
            shared["result"] = ui.last_result = value
            if name == "dashboard" or (name in _quiz_topics and args["interactive"]):
                return value
            if name in ("plan_synthesis", "reaction_network"):
                shared["graph"] = value
                shared["path"] = value.graph.get("path")
            if name == "find_synthesis":
                shared["graph"] = args["G"]
                shared["path"] = value
            if name == "predict_h_nmr":
                proton_plot(value, args["name"])
            _show_tool_value(name, value)
            if name == "solve_synthesis_puzzle":
                for answer in value["answers"].head(3).itertuples():
                    print(f"Answer {answer.answer} · main chain")
                    display(Draw.MolsToGridImage(
                        [Chem.MolFromSmiles(s) for s in answer.structures],
                        legends=["Start", *[f"{i}. {op}" for i, op in enumerate(answer.reagents, 1)]],
                        molsPerRow=min(4, len(answer.structures)),
                    ))
                return f"{value['status']} · {value['checks']} checks"
            if name == "course_checks":
                return f"{value.passed.sum()} / {len(value)} checks passed · practice only"
            if name == "plan_synthesis":
                return route_message(value)

        listen(chapter, refresh)
        listen(exercise if lessons else tool, populate)
        for item in (search, topic, examples):
            listen(item, refresh)
        clear.on_click(reset)
        reload.on_click(populate)
        refresh()
        if course_mode:
            from ._course_hub import _course_hub
            hub = _course_hub(w, course_mode, chapter, exercise if lessons else tool, open_practice)
        if lessons:
            from ._lecture_view import _lecture_view

            mechanisms = _lecture_view(w, course_mode, chapter)
            launch = button("Open topic in Synthesis Studio", "share-alt")

            def launch_topic(_):
                shell.go("Synthesis")
                shared["studio_view"].value = "Scheme"
                shared["synthesis_mode"].value = "Synthesis Studio"
                shared["board"].children[0].open_topic(course_mode, chapter.value)

            launch.on_click(launch_topic)
            form = panel(
                course_mode,
                "Choose a topic and an example. Predict the result, click <b>Run tool</b>, then open "
                "<b>Check your reasoning</b>. Edit the inputs to experiment or restore the original example.",
                [chapter, mechanisms, exercise, launch, hub, description, fields, reload, answer, example],
                execute,
                "Run tool",
            )
            reload.on_click(lambda _: form.clear_previous())
            listen(exercise, form.clear_previous)
            return form
        if course_mode:
            form = panel(
                "CHMC42",
                "Choose a course topic, then a function. Run the example first, then change one input. Molecule fields accept plain SMILES. Use Practice → CHMC42 for a scored quiz.",
                [chapter, tool, hub, reload, description, fields, example],
                execute,
                "Run tool",
            )
            return form

        def choose_function(name):
            if name not in tool.options:
                search.value = ""
                topic.value = "All"
            tool.value = name
            return editors

        shared["choose_function"] = choose_function
        shared["function"] = tool
        listen(tool, lambda: shell.visit(tool.value or "Tool index"))
        form = panel(
            "Tool index",
            "Search or choose a function. Edit its inputs, then click <b>Run tool</b>. Enter a SMILES or molecule name without quotes. Use @variable for existing notebook objects.",
            [line(search, topic), line(tool, reload), description, fields, example],
            execute,
            "Run tool",
            routes=lambda: tool.value == "plan_retrosynthesis",
        )
        return w.VBox([form, line(examples, clear), table])

    def workspace():
        import ast
        import base64
        from .naming import structure_name, _structure_mol
        from .planning import _syn_key

        active = text("Active SMILES", "CC(=O)Oc1ccccc1C(=O)O")
        online = check("Try PubChem if unknown (sends InChIKey)")
        preview = w.HTML()
        message = w.HTML()
        load = button("Load into editor", "pencil")
        load.disabled = True
        try:
            from ._retro_extras import _drawing
            canvas = _drawing(active)
            load.disabled = False
        except ImportError:
            canvas = note("Install anywidget in this kernel to draw, or paste SMILES below.")
        except OSError as exc:
            canvas = note("Could not start the editor: " + escape(str(exc)))

        saved = shell.saved
        keep = button("Save structure", "plus")
        recall = button("Recall", "undo")
        remove = button("Remove", "trash")
        destination = select("Send to", [
            "Retrosynthesis · Target", "Retrosynthesis · Add to stock",
            "Reactions · Starting material", "Reactions · Second reactant",
            "Synthesis · Starting material", "Synthesis · Target",
            "Synthesis · Studio node",
            "Prediction · Substrate", "Prediction · Partner", "Puzzle · Structure",
            "Spectroscopy · Add candidate",
        ])
        position = field(w.BoundedIntText, "Puzzle position (start = 1)", min=1, max=21, value=1)
        send = button("Send structure", "arrow-right", True)

        def refresh():
            message.value = ""
            preview.value = ""
            try:
                mol = _structure_mol(active.value.strip())
            except ValueError:
                preview.value = "Enter a complete structure."
                return
            block = base64.b64encode(Chem.MolToMolBlock(mol).encode()).decode()
            preview.value = (
                _preview(active.value.strip(), 300) + f'<br><a download="structure.mol" '
                f'href="data:chemical/x-mdl-molfile;base64,{block}">Download active structure (.mol)</a>'
            )

        def edit(action):
            try:
                s = _syn_key(_structure_mol(active.value.strip()))
                if action is keep:
                    use_structure(s)
                    message.value = "Saved in this dashboard."
                elif action is load:
                    canvas.smiles = s
                    canvas.load_id += 1
                elif action is send:
                    tab_name, role = destination.value.split(" · ")
                    if tab_name == "Reactions":
                        shell.go("Reactions")
                        shared["reaction_mode"].value = "Named template"
                        if role == "Second reactant":
                            shared["template_mode"].value = "Coupling"
                        shared["template_fields"][role].value = s
                    elif tab_name == "Synthesis":
                        tabs.selected_index = names.index(tab_name)
                        mode = shared["synthesis_mode"]
                        if role == "Studio node":
                            shared["studio_view"].value = "Scheme"
                            mode.value = "Synthesis Studio"
                            shared["board"].children[0].accept_structure(s)
                        else:
                            if role == "Target" or shared["synthesis_fields"][role].layout.display == "none":
                                mode.value = "Plan a route"
                            shared["synthesis_fields"][role].value = s
                    elif tab_name == "Spectroscopy":
                        tabs.selected_index = names.index(tab_name)
                        shared["add_spectral_candidate"](s)
                    elif tab_name == "Retrosynthesis":
                        tabs.selected_index = names.index(tab_name)
                        target, stock, kind = shared["retro_fields"]
                        kind.value = "Compare routes"
                        if role == "Target":
                            target.value = s
                        else:
                            items = [v.strip() for v in stock.value.split(";") if v.strip()]
                            stock.value = "; ".join([*items, s])
                    else:
                        tabs.selected_index = names.index("Tool index")
                        if tab_name == "Prediction":
                            controls = shared["choose_function"]("predict_reaction")
                            if role == "Partner" and controls["reagent"].value not in _partners.keys() | _optional_partners:
                                raise ValueError("Choose a two-input reagent such as Grignard in Predict reaction first.")
                            controls["substrate" if role == "Substrate" else "second"].value = s
                        else:
                            controls = shared["choose_function"]("solve_synthesis_puzzle")
                            entries = ast.literal_eval(controls["structures"].value)
                            if not isinstance(entries, (list, tuple)) or position.value > len(entries):
                                raise ValueError("Choose an existing puzzle position. Edit the puzzle list first.")
                            entries = list(entries)
                            entries[position.value - 1] = s
                            controls["structures"].value = repr(entries)
                    message.value = "Sent to " + escape(destination.value)
            except (ValueError, SyntaxError) as exc:
                tabs.selected_index = names.index("Workspace")
                message.value = escape(str(exc))

        def restore_saved(_):
            if saved.value:
                active.value = saved.value
                if not load.disabled:
                    edit(load)

        def identify():
            info = structure_name(active.value.strip(), online=online.value)
            shared["result"] = ui.last_result = info
            print("Systematic name:", info["name"] or "No verified name")
            if info["title"]:
                print("Also known as:", info["title"])
            print(info["formula"], "·", info["molar_mass"], "g/mol ·", info["smiles"])
            if info["cid"]:
                print("https://pubchem.ncbi.nlm.nih.gov/compound/" + str(info["cid"]))
            return info["source"] or info["status"]

        for control in (load, keep, send):
            control.on_click(edit)
        recall.on_click(restore_saved)
        remove.on_click(lambda _: setattr(saved, "options", [v for v in saved.options if v != saved.value]))
        listen(destination, lambda: visible(position, destination.value.startswith("Puzzle")))
        visible(position, False)
        listen(active, refresh)
        def load_structure(s):
            active.value = s
            if not load.disabled:
                edit(load)
        shared["load_structure"] = load_structure
        from ._project import _project_panel
        project = _project_panel(w, active, saved, load_structure)
        refresh()
        frame = panel(
            "Workspace",
            "Draw, then click <b>Use drawing</b> to update the active structure. "
            "Naming and transfers use the preview below.",
            [canvas, line(active, load), preview, line(saved, keep, recall, remove),
             line(destination, position, send), message, project, online],
            identify, "Name structure",
        )
        listen(active, frame.clear_previous)
        listen(online, frame.clear_previous)
        return frame

    def study_library():
        from ._practice_view import _practice_view
        library = _practice_view(w, field, select, button, line, shared, shell.go)
        mode = w.ToggleButtons(options=["Question library", "Quick quizzes"])
        panel = w.VBox([library])
        quiz = None

        def switch(change):
            nonlocal quiz
            if change.new == "Quick quizzes" and quiz is None:
                quiz = practice()
            panel.children = (library if change.new == "Question library" else quiz,)

        mode.observe(switch, "value")
        return w.VBox([mode, panel])

    def exams():
        from ._exam import _study
        def record():
            shell.save()
            if shell.current == "Home":
                shell.visit("Home")
        study = _study(w, line, select, text, button, field, visible,
                       profile=shell.data["exam"], save=record)
        shared["exam_course"] = study.course
        return study

    def open_practice(course):
        shell.go("Exams")
        selector = shared["exam_course"]
        if not selector.disabled:
            selector.value = course
        elif selector.value != course:
            shell.notice.value = "Finish the current session before switching exam courses."

    def reactions():
        from ._reaction_view import _reaction_view
        from ._arrow_editor import _arrow_editor
        mode = w.ToggleButtons(description="Use", options=["Predict", "Named template", "Mechanism editor"],
                               style={"button_width": "auto"}).add_class("octk-modes")
        shared["reaction_mode"] = mode
        views = {"Predict": _reaction_view(w, shared, use_structure, send_to)}
        body = w.VBox([views["Predict"]])

        def reset_template():
            views["Named template"] = synth(named=True)
            body.children = (views[mode.value],)

        def show_mode():
            if mode.value not in views:
                views[mode.value] = synth(named=True) if mode.value == "Named template" else _arrow_editor(w, shared)
            body.children = (views[mode.value],)

        shared["reset_template"] = reset_template
        listen(mode, show_mode)
        return w.VBox([mode, body])

    def problems():
        from ._problem import _problem_panel
        return _problem_panel(w, field, select, button, line, shared, shell.go)

    def blind():
        from ._blind_view import _blind_view
        return _blind_view(w, shared, field, button, line)

    def sequences():
        from ._sequence_view import _sequence_view
        if "sequence_panel" not in shared:
            shared["sequence_panel"] = _sequence_view(w, shared, field, button, line)
        return shared["sequence_panel"]

    def elucidation():
        from ._elucidation_view import _elucidation_view
        return _elucidation_view(w, shared, field, button, line)

    def reasoning():
        from ._reasoning_view import _reasoning_view
        return _reasoning_view(w, shared, field, button, line)

    def approach():
        from ._approach_view import _approach_view
        return _approach_view(w, shared, field, button, line)

    factories = {
        "Molecules": molecules,
        "Synthesis": synth,
        "Retrosynthesis": retro,
        "Spectroscopy": spectra,
        "Stereochemistry": stereo,
        "Quantum chemistry": quantum,
        "Laboratory": lab,
        "Practice": study_library,
        "Tool index": directory,
        "CHMC42": lambda: directory("CHMC42"),
        "Workspace": workspace,
        "CHMB41": lambda: directory("CHMB41"),
        "CHMB42": lambda: directory("CHMB42"),
        "Exams": exams,
        "Home": lambda: shell.home(),
        "Favorites": lambda: shell.home(),
        "Reactions": reactions,
        "Problems": problems,
        "Blind Test Studio": blind,
        "Validation": validation,
        "Structure elucidation": elucidation,
        "Reaction reasoning": reasoning,
        "3D approach": approach,
    }
    names = list(factories)
    short = [
        "Molecules",
        "Synthesis",
        "Retro",
        "Spectra",
        "Stereo",
        "Quantum",
        "Lab",
        "Practice",
        "Index",
        "CHMC42",
        "Draw",
        "CHMB41",
        "CHMB42",
        "Exams",
        "Home", "Favorites", "Reactions", "Problems", "Blind test", "Validation", "Elucidation",
        "Reasoning", "Approach",
    ]
    aliases = {label.casefold(): i for labels in (names, short) for i, label in enumerate(labels)}
    aliases.update({"network": 1, "reaction network": 1, "tools": 8, "all tools": 8})
    aliases.update({"sequences": 1, "reaction sequences": 1})
    requested = (
        None
        if tab.casefold() in aliases
        else next((n for n in _tool_examples if n.casefold() == tab.casefold()), None)
    )
    if requested:
        aliases[tab.casefold()] = 8
    if tab.casefold() not in aliases:
        raise ValueError("Choose a tab: " + ", ".join(names))
    tabs = w.Tab(children=[w.VBox() for _ in names], layout=w.Layout(width="100%"))
    for i, label in enumerate(short):
        tabs.set_title(i, label)
    tabs.selected_index = aliases[tab.casefold()]
    shell = _Shell(w, tabs, names, {r.function: r for r in tool_index().itertuples()},
                   shared, button, line)
    ui = shell.ui
    def remember_structures(change):
        shell.data["structures"] = list(change.new)
        shell.save()
    shell.saved.observe(remember_structures, "options")

    def result_callback(value):
        shared["result"] = ui.last_result = value
    shared.update(result_callback=result_callback, structure_picker=structure_picker,
                  send_to=send_to, open_practice=open_practice)

    def open_tab():
        i = tabs.selected_index
        if i is None:
            return
        name = names[i]
        host = tabs.children[i]
        if not host.children and name not in ("Home", "Favorites"):
            host.children = (factories[name](),)
        shell.visit((shared["function"].value or name) if name == "Tool index" else name)

    tabs.observe(lambda change: open_tab(), names="selected_index")

    ui.last_result = None
    def dashboard_snapshot():
        current = names[tabs.selected_index]
        return (f'<section class="widget-snapshot">Dashboard · {escape(current)}'
                f'<pre>octk.dashboard({escape(repr(current))})</pre>'
                'Use Export HTML inside the selected tool to save its calculation.</section>')

    ui._report_html = dashboard_snapshot
    open_tab()
    if tab.casefold() in ("sequences", "reaction sequences"):
        shared["studio_view"].value = "Sequences"
    return ui


# Index entries include their prerequisites, so each example can run independently.
_network_setup = (
    'rx = ["primary alcohol to aldehyde", "aldehyde to carboxylic acid", "Jones primary alcohol oxidation"]\n'
    'G = reaction_network("CCO", depth=2, reactions=rx, show=False)\n'
)
for _function, _code in {
    "reaction_network": "draw_reaction_network(G)",
    "draw_reaction_network": "draw_reaction_network(G, forward_only=False)",
    "network_compounds": "network_compounds(G)",
    "find_synthesis": 'path = find_synthesis(G, "CCO", "CC(=O)O")',
    "all_synthesis_paths": 'all_synthesis_paths(G, "CCO", "CC(=O)O")',
    "synthesis_route_table": 'path = find_synthesis(G, "CCO", "CC(=O)O", show=False)\nif path is not None:\n    display(synthesis_route_table(G, path))',
}.items():
    _tool_examples[_function] = ("Synthesis", _network_setup + _code)
_tool_examples["dashboard"] = ("Utilities", 'dashboard("Reaction network")')
