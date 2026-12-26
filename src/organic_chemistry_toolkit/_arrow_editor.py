"""Indexed pair and fishhook practice against verified reaction and course paths."""

from collections import Counter
from html import escape
import re

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from .electron_flow import generate_mechanism


def _site(index):
    return "-".join(map(str, sorted(index))) if isinstance(index, tuple) else str(index)


def _mapped(step):
    return _ledger_mol(step.mapped_before)


def _ledger_mol(text):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(text, params)
    if mol is None:
        raise ValueError("Unreadable intermediate.")
    # SMILES traversal can reorder fragments and atoms after every transfer.
    order = sorted(range(mol.GetNumAtoms()), key=lambda i: mol.GetAtomWithIdx(i).GetAtomMapNum())
    mol = Chem.RenumberAtoms(mol, order)
    for atom in mol.GetAtoms():
        if atom.GetAtomMapNum() != atom.GetIdx() + 1:
            raise ValueError("Incomplete ledger atom map.")
        atom.SetAtomMapNum(0)
    return mol


def _sites(mol, step=None):
    labels = {}
    for a in mol.GetAtoms():
        q = a.GetFormalCharge()
        symbol = ("D" if a.GetIsotope() == 2 and a.GetAtomicNum() == 1 else a.GetSymbol())
        labels[_site(a.GetIdx())] = symbol + (f"{q:+}" if q else "") + "•" * a.GetNumRadicalElectrons()
    for b in mol.GetBonds():
        labels[_site((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))] = str(b.GetBondType()).lower()
    if step is not None and step.electrons_per_arrow == 1:
        for _, target, _ in step.drawing_arrows:
            if isinstance(target, tuple):
                labels.setdefault(_site(target), "forming bond")
    return labels


def _parse(text, sites):
    arrows = []
    for item in text.replace("→", ">").split(";"):
        if not item.strip():
            continue
        match = re.fullmatch(r"\s*(\d+(?:-\d+)?)\s*>\s*(\d+(?:-\d+)?)\s*", item)
        if not match:
            raise ValueError("Use source>target; separate arrows with ; and write bonds as i-j.")
        pair = tuple(_site(tuple(map(int, s.split("-")))) for s in match.groups())
        for s in pair:
            if s not in sites:
                raise ValueError(f"No site {s} here. For a new bond click the receiving atom.")
        if pair[0] == pair[1]:
            raise ValueError("Move electrons to a different site.")
        arrows.append(pair)
    return arrows


def _check(step, mol, arrows):
    # Display convention: new bond ends at its acceptor. Only a complete
    # multiset match earns the ledger's verified after-state.
    expected = Counter((_site(s), _site(t)) for s, t, _ in step.drawing_arrows)
    given = Counter(arrows)
    extra, missing = given - expected, expected - given
    if step.electrons_per_arrow == 1:
        if extra:
            s, t = next(iter(extra))
            if (t, s) in missing:
                raise ValueError(f"Reversed fishhook {s}→{t}. Start at the unpaired electron or splitting bond.")
            if (s, t) in expected:
                raise ValueError(f"Too many fishhooks from {s} to {t}. Each carries one electron.")
            if any(a == s for a, _ in missing):
                raise ValueError(f"Wrong destination for {s}→{t}. Aim at the atom or bond receiving one electron.")
            raise ValueError(f"Unexpected source {s}. Check the radical or splitting bond.")
        if missing:
            raise ValueError(f"Missing {sum(missing.values())} fishhook(s). Account for each electron "
                             "separately, including both electrons of a forming bond.")
    if extra:
        s, t = next(iter(extra))
        if (s, t) in expected:
            raise ValueError(f"Repeated {s}→{t}: this step does not move that pair twice.")
        if (t, s) in missing:
            raise ValueError(f"Reversed {s}→{t}: start at the electron source, not the acceptor.")
        if "-" not in s:
            atom = mol.GetAtomWithIdx(int(s))
            outer = Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum())
            if outer - atom.GetFormalCharge() - atom.GetTotalValence() < 2:
                raise ValueError(f"Atom {s} has no available lone pair by formal charge and valence. "
                                 "Start at a bond or a lone-pair donor.")
        targets = [b for a, b in missing if a == s]
        if targets:
            raise ValueError(f"Wrong destination for {s}→{t}. Check which atom accepts the pair "
                             "or which existing bond gains order.")
        raise ValueError(f"Unexpected source {s}. Check the donor or departing bond in this step.")
    if missing:
        for s, t in missing:
            if "-" not in t and mol.GetAtomWithIdx(int(t)).GetAtomicNum() == 1:
                raise ValueError(f"Missing proton transfer to H {t}. Aim at the explicit hydrogen, "
                                 "and account for the original X–H bond.")
            if "-" in s and any(mol.GetAtomWithIdx(int(i)).GetAtomicNum() == 1 for i in s.split("-")):
                raise ValueError(f"Missing X–H cleavage: move the pair from {s} so hydrogen "
                                 "keeps valence one.")
        raise ValueError(f"Missing {sum(missing.values())} arrow(s). Include simultaneous bond "
                         "changes to preserve charge and valence.")
    return (f"Step {step.step} correct. Verified ledger: charge {Chem.GetFormalCharge(mol):+d} "
            f"→ {step.charge:+d}, {step.electrons} electrons; valence checked. After: {step.after}")


def _compare(text, products):
    def key(smiles):
        mol = Chem.MolFromSmiles(smiles)
        if not mol or not mol.GetNumAtoms():
            raise ValueError("Enter valid product SMILES, separating products with dots.")
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(mol)

    actual, expected = key(text.strip()), key(".".join(products))
    if actual == expected:
        return f"Exact product match: {expected} (including specified stereo)."
    if Chem.MolToSmiles(Chem.MolFromSmiles(actual), False) == Chem.MolToSmiles(
            Chem.MolFromSmiles(expected), False):
        return f"Check stereochemistry or isotope labels. Expected: {expected}"
    return f"Product mismatch. Check connectivity, charge and fragments. Expected: {expected}"


def _scene(mol, step=None):
    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    opts = drawer.drawOptions()
    opts.scalingFactor = 58
    opts.padding = 0.18
    opts.addAtomIndices = True
    opts.maxFontSize = 22
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    sites = {}
    for a in mol.GetAtoms():
        p = drawer.GetDrawCoords(a.GetIdx())
        sites[_site(a.GetIdx())] = [p.x, p.y]
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        sites[_site((i, j))] = [(x + y) / 2 for x, y in zip(sites[str(i)], sites[str(j)])]
    forming = []
    if step is not None:
        for name, label in _sites(mol, step).items():
            if label != "forming bond":
                continue
            left, right = name.split("-")
            x, y = [(a+b)/2 for a, b in zip(sites[left], sites[right])]
            # Keep the selectable new bond clear of existing atom/bond targets.
            while any((x-a)**2 + (y-b)**2 < 32**2 for a, b in sites.values()):
                y += 34
            sites[name] = [x, y]
            forming.append(name)
    return dict(svg=drawer.GetDrawingText(), sites=sites, forming=forming,
                radical=step is not None and step.electrons_per_arrow == 1)


_ESM = """
function render({model, el}) {
  const ns = "http://www.w3.org/2000/svg";
  const node = (name, attrs, parent) => {
    const n = document.createElementNS(ns, name);
    for (const [k,v] of Object.entries(attrs)) n.setAttribute(k,v);
    parent.append(n);
    return n;
  };
  let flow, sites, source, radical;
  function paint() {
    if (!flow) return;
    flow.replaceChildren();
    const seen=new Set();
    for (const [s,t] of model.get("arrows")) {
      if (!sites[s] || !sites[t]) continue;
      const [x,y] = sites[s], [u,v] = sites[t];
      const dx=u-x, dy=v-y, len=Math.hypot(dx,dy);
      if (!len) continue;
      const key=s+">"+t;
      const bend=Math.min(80, Math.max(34, len*.32))*(seen.has(key)?-1:1);
      seen.add(key);
      const a=(x+u)/2+dy*bend/len, b=(y+v)/2-dx*bend/len;
      const r=14/Math.hypot(u-a,v-b), X=u+(a-u)*r, Y=v+(b-v)*r;
      node("path", {class:"octk-flow", d:`M${x} ${y} Q${a} ${b} ${X} ${Y}`,
                    stroke:"#743baf", "stroke-width":3, fill:"none"}, flow);
      node("path", {d:radical?"M0 0 L-11 -6 L-8 0 Z":"M0 0 L-10 -5 L-10 5 Z",fill:"#743baf",
                    transform:`translate(${X} ${Y}) rotate(${Math.atan2(Y-b,X-a)*180/Math.PI})`},flow);
    }
  }
  function draw() {
    el.replaceChildren();
    source=null; flow=null;
    const scene=model.get("scene");
    if (!scene.svg) return;
    sites=scene.sites;
    radical=scene.radical;
    const svg=new DOMParser().parseFromString(scene.svg,"image/svg+xml").documentElement;
    const width=svg.viewBox.baseVal.width;
    const height=Math.max(svg.viewBox.baseVal.height,...Object.values(sites).map(p=>p[1]));
    svg.setAttribute("viewBox",`-65 -65 ${width+130} ${height+130}`);
    svg.setAttribute("width",width+130);
    svg.setAttribute("height",height+130);
    svg.style.background="white";
    svg.style.display="block";
    const status=document.createElement("div");
    status.setAttribute("aria-live","polite");
    status.textContent="Select a source.";
    el.style.overflow="auto";
    el.append(status,svg);
    for (const id of scene.forming) {
      const [x,y]=sites[id];
      for (const atom of id.split("-")) {
        const [a,b]=sites[atom];
        node("line",{x1:a,y1:b,x2:x,y2:y,stroke:"#b45309","stroke-width":2,
                     "stroke-dasharray":"5 4","pointer-events":"none"},svg);
      }
    }
    flow=node("g", {"pointer-events":"none"},svg);
    for (const [id,[x,y]] of Object.entries(sites)) {
      const forming=scene.forming.includes(id);
      const label=(forming?"Forming bond ":id.includes("-")?"Bond ":"Atom ")+id;
      const color=forming?"#b45309":"#07888b";
      const c=node("circle",{cx:x,cy:y,r:15,fill:color,"fill-opacity":.1,stroke:color,
                  "data-site":id,role:"button",tabindex:0,"aria-label":label,cursor:"pointer"},svg);
      node("title",{},c).textContent=label;
      function select() {
        if (!source) {
          source=c;
          c.setAttribute("fill-opacity",.55);
          status.textContent=label+" selected. Choose a target or click again to cancel.";
        } else {
          if (source!==c) model.send({epoch:scene.epoch, from:source.dataset.site, to:id});
          source.setAttribute("fill-opacity",.1);
          source=null;
          status.textContent="Select a source.";
        }
      }
      c.onclick=select;
      c.onkeydown=e=>{if (["Enter"," "].includes(e.key)) {e.preventDefault(); select();}};
    }
    paint();
  }
  model.on("change:scene",draw);
  model.on("change:arrows",paint);
  draw();
  return ()=>{model.off("change:scene",draw);model.off("change:arrows",paint);};
}
export default {render};
"""


def _canvas():
    import anywidget
    import traitlets

    class _Canvas(anywidget.AnyWidget):
        _esm = _ESM
        scene = traitlets.Dict().tag(sync=True)
        arrows = traitlets.List().tag(sync=True)

    return _Canvas()


def _arrow_editor(w, shared):
    from .electron_flow import _donors
    from ._lecture_view import _chapters, _lectures, _flow, _illustrated_path
    from ._lecture_arrows import _conditions, _shown_products

    course = w.Dropdown(description="Practice", options=["Custom", "CHMB41", "CHMB42"])
    unit = w.Dropdown(description="Unit")
    lesson = w.Dropdown(description="Lesson", layout=w.Layout(width="98%"))
    course_fields = w.VBox([unit, lesson])
    course_fields.layout.display = "none"
    conditions, progress, clue = w.HTML(), w.HTML(), w.HTML()
    solution = w.VBox()
    jump = w.Dropdown(description="Edit step", layout=w.Layout(width="200px"))
    hint, reveal, submit = (w.Button(description=s) for s in
                            ("Hint", "Show solution", "Check mechanism"))
    tools = w.HBox([jump, hint, reveal, submit], layout=w.Layout(flex_flow="row wrap"))
    substrate = w.Text(description="SMILES", value="CCBr", continuous_update=False)
    reagent = w.Combobox(description="Reagent", value="NaOH", options=sorted(_donors), continuous_update=False)
    second = w.Text(description="Partner", placeholder="Optional SMILES", continuous_update=False)
    solvent = w.Text(description="Solvent", continuous_update=False)
    faces = w.Checkbox(description="Enumerate faces", indent=False)
    extra = w.Accordion(children=[w.VBox([w.HBox([second, solvent]), shared["structure_picker"](second), faces])],
                        selected_index=None)
    extra.set_title(0, "Partner and conditions")
    load = w.Button(description="Load arrows")
    custom = w.HBox([substrate, reagent, load], layout=w.Layout(flex_flow="row wrap"))
    partners = w.VBox([shared["structure_picker"](substrate), extra])
    paths = w.Dropdown(description="Path", layout=w.Layout(width="95%"))
    heading, feedback, result, notes = (w.HTML() for _ in range(4))
    text = w.Text(description="Arrows", continuous_update=False, layout=w.Layout(width="95%"))
    undo, clear, check, advance, compare = (w.Button(description=s) for s in
        ("Undo arrow", "Clear arrows", "Check step", "Next step", "Compare product"))
    product = w.Text(description="Product", placeholder="Product SMILES", continuous_update=False)
    try:
        canvas = _canvas()
    except ImportError:
        canvas = None
    report = None
    steps = []
    index = epoch = 0
    mol = None
    attempts = {}
    passed = set()
    inputs = ()
    restoring = False
    hint_level = 0

    def update_progress():
        progress.value = (f"<b>{len(passed)}/{len(steps)} steps correct</b> · "
                          "Edit step keeps your arrows for this path. Changing paths resets them."
                          if steps else "")
        compare.disabled = not steps or len(passed) != len(steps)
        advance.disabled = index not in passed or index + 1 >= len(steps)

    def reset():
        nonlocal epoch, restoring, hint_level
        epoch += 1
        restoring = True
        text.value = product.value = ""
        restoring = False
        clue.value = ""
        hint_level = 0
        solution.children = ()
        reveal.description = "Show solution"
        feedback.value = result.value = heading.value = ""
        advance.disabled = compare.disabled = check.disabled = True
        hint.disabled = reveal.disabled = submit.disabled = not steps
        update_progress()
        if canvas is not None:
            canvas.scene = {}
            canvas.arrows = []

    def show_step():
        nonlocal mol, restoring
        reset()
        if not steps:
            return
        step = steps[index]
        mol = _mapped(step)
        sites = _sites(mol, step)
        labels = ", ".join(f"{s}: {name}" for s, name in sites.items())
        kind = ("Fishhooks · one electron each. Aim at the dashed amber site for a forming bond."
                if step.electrons_per_arrow == 1 else
                "Curved arrows · two electrons each. For a new bond aim at the receiving atom.")
        heading.value = (f"<b>Step {index+1}/{len(steps)}</b> · {kind}<br>"
                         f"<code>{escape(step.before)}</code><br>{escape(labels)}")
        check.disabled = False
        if canvas is not None:
            canvas.scene = dict(_scene(mol, step), epoch=epoch)
        restoring = True
        text.value = attempts.get(index, "")
        restoring = False
        update_progress()

    def select(change):
        nonlocal steps, index
        index = 0
        steps = []
        attempts.clear()
        passed.clear()
        conditions.value = ""
        if paths.value is not None:
            frame = report["steps"]
            steps = list(frame[frame.path == paths.value].itertuples())
            if inputs:
                active = report.get("branch_inputs", {}).get(paths.value, inputs)
                conditions.value = (f"<b>{escape(active[0])}</b> · "
                                    + escape(_conditions(active)).replace("\n", "<br>"))
        jump.options = [(str(i+1), i) for i in range(len(steps))]
        if steps:
            jump.value = 0
        show_step()

    def invalidate(change=None):
        nonlocal report, steps, inputs
        inputs = ()
        paths.options = ()
        jump.options = ()
        attempts.clear()
        passed.clear()
        conditions.value = ""
        steps = []
        report = None
        reset()
        notes.value = "Load arrows for the edited inputs."

    def start(_):
        nonlocal report, inputs
        invalidate()
        try:
            if course.value == "Custom":
                report = generate_mechanism(substrate.value.strip(), reagent.value.strip(), show=False,
                                            solvent=solvent.value.strip(), second=second.value.strip() or None,
                                            enumerate_faces=faces.value)
            else:
                if lesson.value is None:
                    return
                pages, _, _, *args = lesson.value
                if not args:
                    notes.value = f"{course.value} · PDF p. {pages} · Illustrated walkthrough only."
                    feedback.value = "No verified arrow path. Open this lesson in the course tab to review it."
                    return
                inputs = tuple(args)
                report = _flow(inputs)
            options = []
            if not report["steps"].empty:
                for number, group in report["steps"].groupby("path"):
                    if (group.verified.all() and group.independent_electrons.eq("pass").all()
                            and group.electrons_per_arrow.isin([1, 2]).all()):
                        row = group.iloc[0]
                        branch = report.get("branch_inputs", {}).get(number)
                        label = branch[2] if branch else f"{row.mechanism} · {row['rank']}"
                        options.append((f"{number} · {label}", int(number)))
            notes.value = escape(" ".join(report["notes"]))
            if not options:
                feedback.value = "No verified arrow path available for these inputs."
                return
            preferred = _illustrated_path(report, course.value, unit.value, pages) if inputs else options[0][1]
            paths.options = options
            paths.value = preferred
        except (ValueError, RuntimeError, KeyError) as exc:
            invalidate()
            feedback.value = escape(str(exc))

    def edit(change):
        feedback.value = result.value = ""
        if steps:
            if not restoring:
                attempts[index] = text.value
                passed.discard(index)
                update_progress()
            try:
                arrows = _parse(text.value, _sites(mol, steps[index]))
            except ValueError as exc:
                feedback.value = escape(str(exc))
                arrows = []
            if canvas is not None:
                canvas.arrows = [list(pair) for pair in arrows]

    def clicked(widget, data, buffers):
        if steps and data.get("epoch") == epoch:
            text.value = (text.value + "; " if text.value else "") + f"{data['from']}>{data['to']}"

    def clear_step(_):
        if steps:
            attempts.pop(index, None)
            passed.discard(index)
            show_step()

    def grade(i):
        step = steps[i]
        before = _mapped(step)
        arrows = _parse(attempts.get(i, ""), _sites(before, step))
        message = _check(step, before, arrows)
        passed.add(i)
        return message

    def validate(_):
        if steps:
            try:
                message = grade(index)
                update_progress()
                if not compare.disabled:
                    message += " Path complete. Compare the lesson products; omit balance species."
                feedback.value = escape(message)
                if not advance.disabled:
                    feedback.value += "<br>Next intermediate:<br>" + _scene(_mapped(steps[index+1]))["svg"]
            except ValueError as exc:
                feedback.value = escape(str(exc))

    def grade_all(_):
        if not steps:
            return
        issues = []
        passed.clear()
        for i in range(len(steps)):
            try:
                grade(i)
            except ValueError as exc:
                issues.append(f"Step {i+1}: {exc}")
        update_progress()
        feedback.value = ("<br>".join(map(escape, issues)) if issues else
                          "Path complete. All arrow steps correct. Compare your final product below.")

    def explain(_):
        nonlocal hint_level
        if steps:
            hint_level += 1
            step = steps[index]
            clue.value = escape(step.action if hint_level == 1 else
                                "Start at: " + ", ".join(_site(s) for s, _, _ in step.drawing_arrows))

    def solve(_):
        if solution.children:
            solution.children = ()
            reveal.description = "Show solution"
        elif steps:
            from ._mechanism_player import _player
            frame = report["steps"]
            selected = dict(report, steps=frame[frame.path == paths.value])
            player = _player(w, selected, paths.value)
            player.children[1].children[-1].value = index + 1
            solution.children = (player,)
            reveal.description = "Hide solution"

    def navigate(change):
        nonlocal index
        if change["new"] is not None and change["new"] != index:
            index = change["new"]
            show_step()

    def finish(_):
        if not compare.disabled:
            try:
                active = report.get("branch_inputs", {}).get(paths.value, inputs)
                expected = (_shown_products(active, report, paths.value) if inputs else
                            report["candidates"].iloc[paths.value-1].products)
                result.value = escape(_compare(product.value, expected))
            except ValueError as exc:
                result.value = escape(str(exc))

    def choose_unit(*_):
        if unit.value is None:
            return
        rows = (_chapters if course.value == "CHMB41" else _lectures)[unit.value]
        lesson.index = None
        lesson.options = [(f"{row[0]} · {row[1]}" + (" (view only)" if len(row) == 3 else ""), row)
                          for row in rows]
        lesson.index = 0

    def choose_course(*_):
        manual = course.value == "Custom"
        custom.layout.display = partners.layout.display = "" if manual else "none"
        course_fields.layout.display = "none" if manual else ""
        if manual:
            start(None)
        else:
            first = course.value == "CHMB41"
            unit.description = "Chapter" if first else "Lecture"
            unit.index = None
            unit.options = list(_chapters if first else _lectures)
            unit.index = 0

    course.observe(choose_course, "value")
    unit.observe(choose_unit, "value")
    lesson.observe(start, "value")
    for field in substrate, reagent, second, solvent, faces:
        field.observe(lambda change: invalidate() if course.value == "Custom" else None, "value")
    paths.observe(select, "value")
    text.observe(edit, "value")
    product.observe(lambda _: setattr(result, "value", ""), "value")
    if canvas is not None:
        canvas.on_msg(clicked)
    load.on_click(start)
    undo.on_click(lambda _: setattr(text, "value", text.value.rpartition(";")[0].strip()))
    clear.on_click(clear_step)
    check.on_click(validate)
    advance.on_click(lambda _: setattr(jump, "value", index+1) if not advance.disabled else None)
    jump.observe(navigate, "value")
    hint.on_click(explain)
    reveal.on_click(solve)
    submit.on_click(grade_all)
    compare.on_click(finish)
    start(None)
    return w.VBox([
        w.VBox([w.HTML("<b>Curved arrow practice</b> · Match the selected verified path. "
                       "Other mechanisms are not assessed."), course, course_fields, conditions]),
        custom, partners, paths, heading,
        w.VBox([progress, tools, clue, solution, w.HTML(
            "Tap a source, then its destination. Or type zero-based source&gt;target pairs "
            "separated by ; (bonds: i-j). Submit all simultaneous arrows together.")]),
        canvas if canvas is not None else w.HTML("Text mode · use the indexed sites above."),
        text, w.HBox([undo, clear, check, advance]), feedback, w.HBox([product, compare]), result, notes,
        shared["structure_picker"](product),
    ]).add_class("octk-arrow-editor")
