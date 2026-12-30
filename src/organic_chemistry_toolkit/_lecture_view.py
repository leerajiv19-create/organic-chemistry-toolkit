"""Course mechanism walkthroughs. Original lecture files stay on the user's machine."""

from html import escape
from io import BytesIO
from pathlib import Path

from ._lecture_paths import _chapters, _lectures


def _flow(inputs):
    from ._lecture_replay import _comparison, _comparisons, _worked
    from .electron_flow import generate_mechanism

    inputs = tuple(inputs)
    if inputs in _comparisons:
        return _comparison(_comparisons[inputs])
    if inputs in _worked:
        return _worked[inputs]()
    return generate_mechanism(*inputs[:3], second=inputs[3] if len(inputs) == 4 else None, show=False)


def _illustrated_path(report, course, unit, pages):
    """A change in candidate ordering must not turn an E2 lesson into SN2."""
    from rdkit import Chem

    products = {
        ("6", "3–6"): "CC(C)Br", ("6", "13–14"): "CCC1(Br)CCCCC1",
        ("6", "13–15"): "CC(C)C(C)(C)Cl", ("6", "29–30"): "CC(C)O",
        ("7", "26–29"): "CCCC=O", ("9", "8–10"): "CC[C@@H](C)O",
        ("9", "49–51"): "CC(C)(C)O", ("9", "65–71"): "CCOC(C)(C)CC",
        ("9", "81–94"): "CC=CC", ("9", "106–114"): "C=C(C)C", ("10", "48–49"): "C1CO1",
        ("10", "9"): "CCC(Br)(C)C",
    }
    target = products.get((unit, pages)) if course == "CHMB41" else None
    paths = report["steps"].path.unique()
    if target is None:
        return int(paths[0])
    for number in paths:
        if Chem.CanonSmiles(target) in report["candidates"].iloc[number-1].products:
            return int(number)
    raise ValueError("The illustrated product has no matching replay.")


def _directing_sites(substrate, candidates):
    """Lecture 2 uses monosubstituted or 1,4-disubstituted benzenes, C1 first."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(substrate)
    anchors = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic() and a.GetDegree() == 3]
    positions = {1: "ortho", 2: "meta", 3: "para"}
    distances = Chem.GetDistanceMatrix(mol)
    labels = {}
    for number, sites in enumerate(candidates.sites, 1):
        site = sites[1][1]
        directions = [positions[distances[site, anchor]] for anchor in anchors]
        labels[number] = f"{directions[0]} to C1"
        if len(anchors) == 2:
            labels[number] += f", {directions[1]} to C4"
    return labels


def _lecture_file(course, unit):
    prefix = ("chapter " if course == "CHMB41" else "lecture ") + unit.replace("–", ",")
    cwd = Path.cwd()
    roots = [cwd, *cwd.parents]
    src = Path(__file__).resolve().parents[1]
    if src.name == "src" and src.parent not in roots:
        roots.append(src.parent)
    for root in roots:
        folder = root / "test problems + data" / course
        if folder.is_dir():
            for path in folder.glob("*.pdf"):
                stem = path.stem.lower()
                if stem.startswith(prefix) and not stem[len(prefix):][:1].isdigit():
                    return path


def _lecture_view(w, course, topic):
    from ._mechanism_player import _player

    groups = _chapters if course == "CHMB41" else _lectures
    label = "Ch." if course == "CHMB41" else "L."
    entries = {f"{label} {unit} · {row[1]}": (unit, row)
               for unit, group in groups.items() for row in group}
    choose = w.Dropdown(description="Lecture mechanism", options=list(entries),
                        style={"description_width": "initial"}, layout=w.Layout(width="100%"))
    source = w.Button(description="View lecture page", icon="book", layout=w.Layout(width="auto"))
    info, lesson, original = w.HTML(), w.VBox(), w.VBox()
    reaction = w.VBox()
    tabs = w.Tab(children=[reaction, lesson], selected_index=0)
    tabs.set_title(0, "Reaction")
    tabs.set_title(1, "Full mechanism")
    current = {}
    selected_pdf = {}

    def select_topic(*_):
        unit = topic.value.split()[0]
        first = next((name for name, (key, _) in entries.items() if key == unit), next(iter(entries)))
        if first == choose.value:
            reset()
        else:
            choose.value = first

    def reset(*_):
        tabs.selected_index = 0
        current.clear()
        reaction.children = lesson.children = original.children = ()
        unit, (pages, _, _, *inputs) = entries[choose.value]
        kind = "Arrow playback" if inputs else "Illustrated walkthrough"
        info.value = (f"{course} · {label} {unit} · PDF p. {pages} · {kind} · "
                      f"{len(entries)} examples in this course<br>"
                      "<b>Gold</b> marks the reaction site. In playback, follow the highlighted "
                      "electron sources before the step and their destinations afterwards.")
        try:
            from ._lecture_structures import _reaction_images

            if inputs:
                report = _flow(inputs)
                selected = _illustrated_path(report, course, unit, pages)
                current.update(report=report, selected=selected)
                draw_path(inputs, report, selected)
            else:
                reaction.children = tuple(_reaction_images(w, course, unit, pages))
        except (ImportError, ValueError, RuntimeError) as exc:
            reaction.children = (w.HTML(f"Drawing unavailable: {escape(str(exc))}"),)

    def draw_path(inputs, report, number):
        from ._answer_key import _arrow_panel, _cation_migration
        from ._arrow_editor import _ledger_mol
        from ._lecture_arrows import _conditions, _shown_products
        from ._lecture_structures import _reaction_image

        inputs = report.get("branch_inputs", {}).get(number, inputs)
        products = _shown_products(inputs, report, number)
        steps = report["steps"]
        panels = [_reaction_image(w, inputs[0], ".".join(products), _conditions(inputs),
                                  path=steps[steps.path == number])]
        for step in report["steps"].itertuples():
            if step.path != number or not (move := _cation_migration(step)):
                continue
            donor, group, acceptor, label = move
            kind = "hydride" if label == "H" else "methyl"
            ring = _ledger_mol(step.mapped_before).GetAtomWithIdx(donor).IsInRing()
            panels.append(w.HTML(
                f"<b>Step {step.step} · 1,2-{kind} shift</b> — Follow the highlighted "
                f"{'ring ' if ring else ''}{label}({group}). The C({donor})–{label} bond pair moves to "
                f"C({acceptor}), leaving the positive charge on C({donor})."))
            panels.append(w.HBox([w.Image(value=_arrow_panel(step, after=after, full=True),
                                         format="png", layout=w.Layout(width="49%"))
                                  for after in (False, True)]))
        reaction.children = tuple(panels)

    def view_page(_):
        unit, row = entries[choose.value]
        cited = int(row[0].split("–")[0])
        page = w.BoundedIntText(description="PDF page", min=1, max=999, value=cited)
        image, message = w.Image(format="png", layout=w.Layout(width="100%")), w.HTML()
        image.add_class("octk-lecture-page")
        upload = w.FileUpload(description="Choose PDF", accept=".pdf", multiple=False)
        close = w.Button(description="Hide lecture")

        def render(*_):
            image.value = b""
            message.value = "Opening lecture page…"
            try:
                if unit in selected_pdf:
                    name, pdf = selected_pdf[unit]
                else:
                    path = _lecture_file(course, unit)
                    if not path:
                        message.value = (f"Course PDFs are not included. Click <b>Choose PDF</b> to open your "
                                         f"original PDF for {course} {label} {unit} at page {cited}. "
                                         "Without a PDF, select the <b>Full mechanism</b> tab.")
                        return
                    name, pdf = path.name, path.read_bytes()
                from ._spectrum_image import _page

                data = BytesIO()
                _page(pdf, page.value).save(data, format="PNG")
                image.value = data.getvalue()
                message.value = f"{escape(name)} · PDF page {page.value}"
            except ImportError as exc:
                message.value = (f"{escape(str(exc))} Run <code>%pip install pypdfium2</code> "
                                 "in this notebook and restart the kernel.")
            except (OSError, ValueError, RuntimeError) as exc:
                message.value = f"Could not open lecture page: {escape(str(exc))}"

        def use_pdf(change):
            if change.new:
                file = change.new[0]
                selected_pdf[unit] = (file["name"], bytes(file["content"]))
                upload.value = ()
                render()

        upload.observe(use_pdf, names="value")
        close.on_click(lambda _: setattr(original, "children", ()))
        page.observe(render, names="value")
        controls = w.HBox([page, upload, close], layout=w.Layout(flex_flow="row wrap"))
        original.children = (message, controls, image)
        render()

    def display():
        from ._lecture_structures import _illustration
        from ._step_animation import _movie, _movie_button

        unit, (pages, name, stages, *inputs) = entries[choose.value]
        lines = "".join(f"<li>{escape(text)}</li>" for text in stages.split("|"))
        summary = w.HTML(f"<b>{escape(name)}</b><ol>{lines}</ol>")
        lesson.children = (summary,)
        if not inputs:
            if file := _movie(course, unit, entries[choose.value][1], 1):
                lesson.children += (_movie_button(w, file),)
            lesson.children += (_illustration(w, course, unit, pages),)
            return
        report = current.get("report") or _flow(inputs)
        steps = report["steps"]
        if steps.empty:
            lesson.children += (w.HTML("No arrow replay available for this input."),)
            return
        # Select the illustrated branch, not necessarily the first or most favored.
        selected = current.get("selected") or _illustrated_path(report, course, unit, pages)
        overview = w.VBox()
        branches = report.get("branch_inputs", {})
        labels = {i: branch[2] for i, branch in branches.items()} or None
        if not branches and course == "CHMB42" and unit == "2" and inputs[1] == "Br2/FeBr3":
            labels = _directing_sites(inputs[0], report["candidates"])

        def outline(rows):
            from ._answer_key import _arrow_panel

            active = branches.get(rows[0].path, inputs)
            if branches:
                summary.value = (f"<b>{escape(name)} · {escape(active[2])}</b>"
                                 f"<ol>{lines}</ol>")
            elif rows[0].path == selected:
                summary.value = f"<b>{escape(name)}</b><ol>{lines}</ol>"
            else:
                alternatives = "".join(f"<li>{escape(step.action)}</li>" for step in rows)
                summary.value = (f"<b>{escape(name)} · alternative path {rows[0].path}</b>"
                                 f"<ol>{alternatives}</ol>"
                                 f"<details><summary>Compare with lecture path {selected}</summary>"
                                 f"<ol>{lines}</ol></details>")
            if report is current.get("report") and rows[0].path != current["selected"]:
                draw_path(inputs, report, rows[0].path)
                current["selected"] = rows[0].path
            panels = [w.HTML(f"<b>All {len(rows)} arrow steps · path {rows[0].path}</b> · "
                             f"{escape(' · '.join(filter(None, active)))}")]
            if labels and not branches:
                site = labels[rows[0].path]
                charges = "C2, C4 and C6" if site.startswith("meta") else "C1, C3 and C5"
                panels.append(w.HTML(
                    f"<b>Br enters {site}.</b> "
                    f"In the σ complex, draw the positive charge at {charges} in turn. "
                    "These are resonance contributors of one intermediate."))
            for step in rows:
                caption = f"<b>{step.step}. {escape(step.action)}</b><br>{escape(step.arrow_guide)}"
                if len(rows) == 1 and not labels:
                    panels[0].value += "<br>" + caption
                else:
                    panels.append(w.HTML(caption))
                panels.append(w.Image(value=_arrow_panel(step, full=True), format="png",
                                      layout=w.Layout(max_width="100%")))
            panels.append(w.HTML("<b>Final state</b>"))
            panels.append(w.Image(value=_arrow_panel(rows[-1], full=True, after=True), format="png",
                                  layout=w.Layout(max_width="100%")))
            overview.children = tuple(panels)

        row = entries[choose.value][1]

        def movie(rows):
            from ._lecture_arrows import _conditions, _shown_products
            number = rows[0].path
            active = branches.get(number, inputs)
            products = _shown_products(active, report, number)
            if file := _movie(course, unit, row, number, rows, _conditions(active), products):
                yield _movie_button(w, file)

        notes = "".join(f"<li>{escape(str(n))}</li>" for n in report["notes"])
        intro = ("Choose a separate worked example under Replay path. Check its starting structure "
                 "and conditions before comparing products." if branches else
                 f"Practice model · initial path {selected} illustrates the lesson. "
                 "Other paths are alternatives, not later steps.")
        assumptions = w.HTML(intro + f"<details><summary>Model assumptions</summary><ul>{notes}</ul></details>")
        player = _player(w, report, selected, overview=outline, path_labels=labels,
                         spoilers=(summary, assumptions, overview), movie=movie)
        lesson.children += (assumptions, player, overview)

    topic.observe(select_topic, names="value")
    choose.observe(reset, names="value")
    def run(change):
        if change.new != 1 or lesson.children:
            return
        try:
            display()
        except (ImportError, ValueError, RuntimeError) as exc:
            lesson.children += (w.HTML(f"Drawing unavailable: {escape(str(exc))}"),)

    tabs.observe(run, names="selected_index")
    source.on_click(view_page)
    select_topic()
    return w.VBox([choose, info, source, original, tabs], layout=w.Layout(width="100%"))
