"""Synthesis Studio. Linear and Freeform edit the same project and history."""

from base64 import b64encode
from copy import deepcopy
from html import escape
import json
from math import hypot

from rdkit import rdBase

from ._scheme_graph import _fill, _gap, _place, _read_project, _remove, _solve, _splice, _validate
from ._studio_examples import _course_projects, _examples
from ._studio_view import _linear, _pdf, _review
from ._route_view import _drawing, _replay
from .puzzles import _profiles, _structure, reaction_registry


def _link(data, name, mime, label):
    return (f'<a download="{name}" href="data:{mime};base64,{b64encode(data).decode()}">'
            f'{label}</a>')


def _image(text):
    if _gap(text):
        return ""
    try:
        with rdBase.BlockLogs():
            return _drawing(_structure(text))
    except ValueError:
        return ""


def _svg(board, selected=None, *, result=False):
    nodes = board["nodes"]
    width = max(840, max(x for _, x, y in nodes)+210)
    height = max(410, max(y for _, x, y in nodes)+175)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
             'style="background:#f2f7f8;touch-action:none;user-select:none" '
             f'aria-label="{"Solved scheme" if result else "Reaction board"}">']
    for i, edge in enumerate(board["arrows"]):
        a, b, c, op = edge[:4]
        for start in dict.fromkeys([a] if b is None else [a, b]):
            _, x, y = nodes[start]
            _, u, v = nodes[c]
            dx, dy = u-x, v-y
            length = max(1, hypot(dx, dy))
            nx, ny = dx/length, dy/length
            r = 1/max(abs(nx)/91, abs(ny)/72, .0001)
            x1, y1, x2, y2 = x+90+nx*r, y+72+ny*r, u+90-nx*r, v+72-ny*r
            label = (op or "?") if start == a else "+ partner"
            if b == a:
                label += " ×2 inputs"
            parts.append(f'<g data-edge="{i}" style="cursor:pointer"><title>A{i+1}: {escape(label)}</title>'
                         f'<path stroke="transparent" stroke-width="14" d="M{x1} {y1}L{x2} {y2}"/>'
                         f'<path stroke="#16746c" stroke-width="2" d="M{x1} {y1}L{x2} {y2}"/>'
                         f'<path fill="#16746c" d="M{x2} {y2}l{-10*nx+5*ny} {-10*ny-5*nx}'
                         f'l{-10*ny} {10*nx}Z"/>'
                         f'<text x="{(x1+x2)/2}" y="{(y1+y2)/2-9}" text-anchor="middle" '
                         f'font-size="12" fill="#164457">A{i+1} {escape(label[:16])}</text></g>')
    for i, (s, x, y) in enumerate(nodes):
        image = _image(s)
        color = "#00766d" if i == selected else "#8ca6ad"
        attrs = "" if result else f'data-node="{i}" style="cursor:grab"'
        parts.append(f'<g {attrs} transform="translate({x} {y})">'
                     f'<title>M{i+1}: {escape(s)}</title>'
                     f'<rect width="180" height="144" rx="10" fill="white" stroke="{color}" stroke-width="2"/>'
                     f'<text x="10" y="19" fill="#17645e" font-weight="bold">M{i+1}</text>')
        if image:
            payload = b64encode(image.encode()).decode()
            parts.append(f'<image x="4" y="21" width="172" height="95" href="data:image/svg+xml;base64,{payload}"/>')
        else:
            parts.append('<text x="90" y="80" text-anchor="middle" fill="#526877">?</text>')
        parts.append(f'<text x="90" y="132" text-anchor="middle" font-size="12" fill="#243c47">'
                     f'{escape(s[:23] or "?")}</text></g>')
    return "".join(parts) + "</svg>"


def _surface(w, send):
    try:
        import anywidget
        import traitlets
    except ImportError:
        return w.HTML()

    class Board(anywidget.AnyWidget):
        value = traitlets.Unicode().tag(sync=True)
        _esm = """
        export function render({model, el}) {
          el.style.cssText="overflow:auto;max-height:550px;width:100%";
          let active=null;
          function paint(){active=null;el.innerHTML=model.get("value")}
          function down(e){
            const g=e.target.closest("[data-node]");
            if(!g){
              const edge=e.target.closest("[data-edge]");
              if(edge)model.send({edge:+edge.dataset.edge});
              return;
            }
            const {e:x,f:y}=g.transform.baseVal.getItem(0).matrix;
            active={g,x,y,dx:e.clientX-x,dy:e.clientY-y};
            el.setPointerCapture(e.pointerId);e.preventDefault();
          }
          function move(e){
            if(!active)return;
            const bound=x=>Math.min(4000,Math.max(0,Math.round(x)));
            active.x=bound(e.clientX-active.dx); active.y=bound(e.clientY-active.dy);
            active.g.setAttribute("transform",`translate(${active.x} ${active.y})`);
          }
          function up(){
            if(!active)return;
            const {g,x,y}=active;active=null;
            model.send({node:+g.dataset.node,x,y});
          }
          const events={pointerdown:down,pointermove:move,pointerup:up,pointercancel:paint};
          for(const [k,f] of Object.entries(events))el.addEventListener(k,f);
          model.on("change:value",paint);paint();
          return ()=>{model.off("change:value",paint);
            for(const [k,f] of Object.entries(events))el.removeEventListener(k,f)};
        }"""

    view = Board()
    view.on_msg(lambda _, data, buffers: send(data))
    return view


def _whiteboard(w, shared, invalidate, run):
    examples = _examples()
    courses = _course_projects()
    collection = w.Dropdown(description="Example collection", options=["General", *courses],
                            style={"description_width": "initial"})
    example = w.Dropdown(description="Studio example", options=list(examples),
                         style={"description_width": "initial"}, layout=w.Layout(width="365px"))
    layout = w.ToggleButtons(description="Layout", options=["Linear", "Freeform"])
    goal, help_text = w.HTML(), w.HTML()
    board = examples[example.value][1]
    linear = w.VBox()
    past, future = [], []
    busy = False
    picker = w.VBox()
    info, download = w.HTML(), w.HTML()
    choices = w.Text(description="Choices", continuous_update=False, layout=w.Layout(width="96%"),
                     placeholder="Optional reagents for ? arrows, separated by ;")
    starts = w.Text(description="Starts", continuous_update=False, layout=w.Layout(width="96%"),
                    placeholder="For one unknown starting node, e.g. CCO; CCCO")
    solvent = w.Text(description="Solvent", continuous_update=False)
    temp = w.Text(description="°C", continuous_update=False, layout=w.Layout(width="175px"))
    position = w.Dropdown(description="Arrow", layout=w.Layout(width="170px"))
    smiles = w.Text(description="Structure", continuous_update=False, placeholder="SMILES, ? or formula:…")
    op = w.Combobox(description="Operation", options=sorted(set(_profiles) | set(reaction_registry)),
                    continuous_update=False, ensure_option=False)
    node, arrow, source, partner, product = [w.Dropdown(description=label, style={"description_width": "initial"},
                                                          layout=w.Layout(width="160px"))
                                            for label in ("Node", "Edit arrow", "From", "Partner", "To")]
    x, y = [w.BoundedIntText(description=label, min=0, max=4000, continuous_update=False,
                            layout=w.Layout(width="110px"), style={"description_width": "initial"})
            for label in ("X", "Y")]
    upload = w.FileUpload(accept=".json", multiple=False, description="Open project")
    suggestions = w.VBox()
    depth = w.BoundedIntText(description="Steps", value=3, min=1, max=8, layout=w.Layout(width="155px"))

    def line(*controls):
        return w.HBox(controls, layout=w.Layout(flex_flow="row wrap"))

    def guarded(fn, *, forward=False):
        def action(*args):
            try:
                info.value = ""
                if forward:
                    fn(*args)
                else:
                    fn()
            except (ValueError, TypeError, RuntimeError) as exc:
                info.value = "<b>Check scheme:</b> " + escape(str(exc))
        return action

    def button(label, fn):
        b = w.Button(description=label, layout=w.Layout(width="auto"))
        b.on_click(guarded(fn))
        return b

    def close():
        if picker.children:
            toggle, body = picker.children[0].children
            if body.children:
                toggle.click()
            picker.children = ()

    def draw(control=smiles):
        close()
        editor = shared["structure_picker"](control)
        picker.children = (editor,)
        editor.children[0].click()

    def display_node(*_):
        nonlocal busy
        if not busy and node.value is not None:
            busy = True
            close()
            smiles.value, x.value, y.value = board["nodes"][node.value]
            surface.value = _svg(board, node.value)
            busy = False

    def display_edge(*_):
        nonlocal busy
        if busy:
            return
        busy = True
        if arrow.value is not None and arrow.value >= 0:
            edge = board["arrows"][arrow.value]
            source.value, partner.value, product.value, op.value = edge[:4]
            solvent.value, temp.value = edge[4:] or ("", "")
        else:
            source.value, partner.value, product.value, op.value = node.value, None, len(board["nodes"])-1, "?"
            solvent.value = temp.value = ""
        busy = False

    def picture(s):
        image = _image(s) or ("?" if _gap(s) else "Check SMILES")
        return ('<div style="height:122px;display:grid;place-items:center;border:1px solid #8ca6ad;'
                'border-radius:10px;font-size:18px">' + image + "</div>")

    def inline(kind, index, value):
        new = deepcopy(board)
        rebuild = False
        if kind == "node":
            new["nodes"][index][0] = value
        else:
            e = new["arrows"][index]
            if kind == "op":
                e[3] = value or "?"
            elif kind == "partner":
                if e[1] is None and value:
                    e[1] = len(new["nodes"])
                    new["nodes"].append([value, *_place(new, e[0], partner=True)])
                    rebuild = True
                elif e[1] is not None and not value:
                    j, e[1] = e[1], None
                    _remove(new, j)
                    rebuild = True
                elif e[1] is not None:
                    new["nodes"][e[1]][0] = value
            else:
                e[4:] = e[4:] or ["", ""]
                e[4 if kind == "solvent" else 5] = value
                if not any(e[4:]):
                    del e[4:]
        try:
            commit(new, full=rebuild)
        except ValueError:
            refresh(node.value)
            raise

    def render():
        close()
        straight = layout.value == "Linear"
        linear.layout.display = "" if straight else "none"
        free.layout.display = "none" if straight else ""
        linear.children = _linear(w, board, picture, guarded(inline, forward=True), draw) if straight else ()
        help_text.value = (
            "Type or draw directly. Add arrow extends the last product. Insert before the selected arrow; "
            "Delete bypasses its product. Shared molecules keep the same M number."
            if straight else
            "Drag or select a node. To connect molecules, choose New or an arrow, edit inputs and "
            "conditions, then click <b>Set arrow</b>. Use Add arrow to extend the selected node.")

    def refresh(selected=0, edge=-1):
        nonlocal busy
        busy = True
        opts = [(f"M{i+1}", i) for i in range(len(board["nodes"]))]
        node.options = source.options = product.options = opts
        partner.options = [("None", None), *opts]
        node.value = min(selected, len(opts)-1)
        arrow.options = [("New", -1)] + [(f"A{i+1}", i) for i in range(len(board["arrows"]))]
        arrow.value = edge if edge < len(board["arrows"]) else -1
        position.options = arrow.options[1:]
        if position.options:
            position.value = max(0, arrow.value)
        insert.disabled = delete.disabled = not position.options
        choices.value = board["choices"]
        starts.value = board.get("starts", "")
        busy = False
        display_node()
        display_edge()
        render()

    def changed():
        undo.disabled, redo.disabled = not past, not future
        info.value = download.value = ""
        suggestions.children = ()
        invalidate()

    def commit(new, *, selected=None, edge=-1, full=True, history=True):
        nonlocal board
        _validate(new)
        if new == board:
            return
        if history:
            past.append(board)
            del past[:-60]
            future.clear()
        board = new
        changed()
        if full:
            refresh(node.value if selected is None else selected, edge)
        elif layout.value == "Freeform":
            surface.value = _svg(board, node.value)

    def edit(*_):
        if busy:
            return
        new = deepcopy(board)
        if layout.value == "Freeform":
            new["nodes"][node.value] = [smiles.value.strip(), x.value, y.value]
        new["choices"] = choices.value
        new["starts"] = starts.value
        commit(new, full=False)

    def move(data):
        if "edge" in data:
            if data["edge"] in range(len(board["arrows"])):
                arrow.value = data["edge"]
        elif data.get("node") in range(len(board["nodes"])):
            node.value = data["node"]
            new = deepcopy(board)
            new["nodes"][node.value][1:] = [data["x"], data["y"]]
            commit(new, edge=arrow.value)

    surface = _surface(w, move)

    def add():
        new = deepcopy(board)
        new["nodes"].append(["?", *_place(new, node.value, partner=True)])
        start = node.value
        commit(new, selected=len(board["nodes"]))
        source.value = start

    def extend():
        new = deepcopy(board)
        order = _validate(new)
        start = node.value
        if layout.value == "Linear" and order:
            start = new["arrows"][order[-1]][2]
        j = len(new["nodes"])
        new["nodes"].append(["?", *_place(new, start)])
        new["arrows"].append([start, None, j, "?"])
        commit(new, selected=j, edge=len(new["arrows"])-1)

    def splice(insert):
        i = position.value
        new = _splice(board, i, insert)
        commit(new, edge=min(i, len(new["arrows"])-1))

    def remove():
        new = deepcopy(board)
        _remove(new, node.value)
        commit(new)

    def draft():
        edge = [source.value, partner.value, product.value, op.value.strip() or "?"]
        if solvent.value.strip() or temp.value.strip():
            edge.extend([solvent.value.strip(), temp.value.strip()])
        return edge

    def pending():
        if arrow.value == -1:
            return bool(op.value.strip() not in ("", "?") or solvent.value or temp.value or partner.value is not None)
        return draft() != board["arrows"][arrow.value]

    def connect(delete=False):
        new = deepcopy(board)
        i = arrow.value
        edge = draft()
        if delete:
            if i == -1:
                raise ValueError("Select an existing arrow to remove.")
            new["arrows"].pop(i)
            i = -1
        elif i == -1:
            i = len(new["arrows"])
            new["arrows"].append(edge)
        else:
            new["arrows"][i] = edge
        commit(new, edge=i)

    def restore(stack, other):
        if stack:
            other.append(board)
            commit(stack.pop(), history=False)

    def save():
        if layout.value == "Freeform" and pending():
            raise ValueError("Click Set arrow or Discard edit before saving.")
        download.value = _link(json.dumps(dict(board, layout=layout.value)).encode(), "synthesis.json", "application/json",
                               "Download project")

    def load():
        if upload.value:
            data = upload.value[0]["content"]
            upload.value = ()
            open_project(_read_project(data))

    def open_project(data):
        project = deepcopy(data)
        view = project.pop("layout", "Freeform")
        commit(project, selected=0)
        layout.value = view

    def accept_structure(value):
        if layout.value == "Freeform" and pending():
            raise ValueError("Finish the pending Studio arrow before sending a structure.")
        new = deepcopy(board)
        new["nodes"][node.value][0] = value
        commit(new)

    def suggest():
        from .route_planner import plan_retrosynthesis
        from ._route_view import _route_view

        suggestions.children = ()
        target = node.value
        made = {e[2] for e in board["arrows"]}
        stock = [_structure(s) for i, (s, _, _) in enumerate(board["nodes"])
                 if i != target and i not in made and not _gap(s)]
        target_text = board["nodes"][target][0].strip()
        if _gap(target_text):
            raise ValueError("Select a known target node.")
        result = plan_retrosynthesis(_structure(target_text), stock, max_steps=depth.value,
                                     max_nodes=60, stock_only=bool(stock), diverse_cuts=True, show=False,
                                     review_competition=True, prioritize_selectivity=True)
        shared["result_callback"](result)
        suggestions.children = (
            w.HTML(f"<b>Alternatives for M{target+1}</b> · "
                   + ("Known starting nodes only. " if stock else "No stock supplied; precursors are suggestions. ")
                   + "Searches independently of arrows, conditions, Starts and Choices. Open in Studio replaces the scheme; "
                   "Undo restores it."),
            _route_view(w, result, lambda s: shared["send_to"](s, "Workspace"),
                        open_board=open_project))

    def calculate():
        if layout.value == "Freeform" and pending():
            raise ValueError("Click Set arrow or Discard edit before running.")
        report = _solve(board)
        shared["result_callback"](report)
        answers, notes = report["answers"], report["notes"]
        summary = w.HTML(f"<b>{len(answers)} complete schemes · {report['checks']} checks</b><br>"
                         + "<br>".join(map(escape, notes)))
        if not answers:
            summary._report_html = lambda: summary.value
            return summary
        select = w.Dropdown(description="Scheme", options=[(str(i+1), i) for i in range(len(answers))])
        inspect = w.Dropdown(description="Inspect", options=[(f"A{s.edge+1}", i)
                                                           for i, s in enumerate(answers[0][1])])
        details, replay, pdf = w.HTML(), w.HTML(), w.HTML()
        original = board
        steps_by_edge = {s.edge: i for i, s in enumerate(answers[0][1])}

        def replay_click(data):
            if data.get("edge") in steps_by_edge:
                inspect.value = steps_by_edge[data["edge"]]
                guarded(explain)()

        preview = _surface(w, replay_click)

        def show(*_):
            answer = answers[select.value]
            preview.value = _svg(_fill(original, answer), result=True)
            replay.value = pdf.value = ""
            details.value = "".join(f"<p><b>A{s.edge+1} · {escape(s.reagent)}</b> · "
                                    f"{escape(' + '.join(filter(None, [s.substrate, s.partner])))} → "
                                    f"<code>{escape(s.product)}</code><br>"
                                    + "<br>".join(map(escape, _review(s))) + "</p>" for s in answer[1])

        def explain():
            s = answers[select.value][1][inspect.value]
            replay.value = f"<b>Arrow A{s.edge+1}</b><br>" + _replay(dict(
                inputs=tuple(filter(None, (s.substrate, s.partner))), reaction=s.template,
                forward_product=s.product, conditions=s.reagent, settings=s.settings))

        def export():
            steps = answers[select.value][1]
            reviews = [[f"Arrow A{s.edge+1}", *_review(s)] for s in steps]
            pdf.value = _link(_pdf(steps, reviews, notes), "synthesis.pdf", "application/pdf", "Download route PDF")

        select.observe(show, "value")
        inspect.observe(lambda _: setattr(replay, "value", ""), "value")
        show()
        view = w.VBox([summary, line(select, button("Apply scheme", lambda: commit(_fill(original, answers[select.value]))),
                                     button("Build route PDF", export)), pdf,
                       w.HTML("Click an arrow in the solved scheme or use Inspect to replay a supported mechanism."),
                       preview, line(inspect, button("Replay arrow", explain)), replay, details])
        view._report_html = lambda: summary.value + preview.value + details.value + replay.value
        return view

    undo = button("Undo", lambda: restore(past, future))
    redo = button("Redo", lambda: restore(future, past))
    undo.disabled = redo.disabled = True
    node.observe(display_node, "value")
    arrow.observe(display_edge, "value")
    node.observe(lambda _: setattr(suggestions, "children", ()), "value")
    depth.observe(lambda _: setattr(suggestions, "children", ()), "value")
    for field in (smiles, x, y, choices, starts):
        field.observe(guarded(edit), "value")
    upload.observe(guarded(load), "value")
    insert = button("Insert arrow", lambda: splice(True))
    delete = button("Delete arrow", lambda: splice(False))
    free = w.VBox([w.Box([surface], layout=w.Layout(overflow="auto", width="100%")),
                   line(smiles, x, y, button("Draw node", draw), button("Add node", add),
                        button("Remove node", remove)),
                   line(arrow, source, partner, product), line(op, solvent, temp),
                   line(button("Set arrow", connect), button("Discard edit", display_edge),
                        button("Remove arrow", lambda: connect(True)))])

    def switch(change):
        if change.old == "Freeform" and pending():
            layout.unobserve(switch, "value")
            layout.value = change.old
            layout.observe(switch, "value")
            info.value = "Click Set arrow or Discard edit before switching layouts."
            return
        download.value = ""
        refresh(node.value, arrow.value)

    def describe(*_):
        if not example.value:
            return
        course = courses.get(collection.value)
        if course:
            topic, prompt, _ = course[example.value]
            heading = f"{collection.value} · {topic}"
        else:
            heading, prompt = "Example goal", examples[example.value][0]
        goal.value = f"<b>{escape(heading)}:</b> {escape(prompt)}"

    def choose_collection(*_):
        example.options = list(courses.get(collection.value, examples))
        describe()

    def load_example():
        project = courses.get(collection.value, examples)[example.value][-1]
        display_edge()
        open_project(dict(project, layout=project.get("layout", "Linear")))

    def run_example():
        load_example()
        run()

    def blank():
        new = dict(version=1, nodes=[["?", 20, 25]], arrows=[], choices="")
        if layout.value == "Linear":
            new["nodes"].append(["?", 340, 25])
            new["arrows"].append([0, None, 1, "?"])
        commit(new, selected=0)

    layout.observe(switch, "value")
    collection.observe(choose_collection, "value")
    example.observe(describe, "value")
    describe()
    refresh()
    from ._dashboard_fields import _fields
    from ._parameter_help import _help_html

    glossary = _fields["Synthesis Studio"]
    op.tooltip, partner.tooltip = glossary["Operation"], glossary["Partner"]
    panel = w.VBox([
        line(collection, example, button("Load example", load_example), button("Run example", run_example)), goal,
        w.HTML(_help_html("How to fill in Operation, Partner and other Studio fields", glossary.items())),
        line(layout, button("New scheme", blank), undo, redo, button("Save project", save), upload),
        download, help_text, line(node, button("Add arrow", extend), position, insert, delete),
        linear, free, picker, choices, starts, info,
        line(depth, button("Suggest routes to node", suggest)), suggestions])
    panel.calculate = calculate
    panel.load = open_project
    def open_topic(course, topic):
        collection.value = course
        example.value = next(name for name, entry in courses[course].items() if entry[0] == topic)
        load_example()
    panel.open_topic = open_topic
    panel.accept_structure = accept_structure
    return panel
