"""Guided two-electron arrow practice against generate_mechanism ledgers."""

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


def _sites(mol):
    labels = {}
    for a in mol.GetAtoms():
        q = a.GetFormalCharge()
        symbol = ("D" if a.GetIsotope() == 2 and a.GetAtomicNum() == 1 else a.GetSymbol())
        labels[_site(a.GetIdx())] = symbol + (f"{q:+}" if q else "")
    for b in mol.GetBonds():
        labels[_site((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))] = str(b.GetBondType()).lower()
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


def _scene(mol):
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
    return dict(svg=drawer.GetDrawingText(), sites=sites)


_ESM = """
function render({model, el}) {
  const ns = "http://www.w3.org/2000/svg";
  const node = (name, attrs, parent) => {
    const n = document.createElementNS(ns, name);
    for (const [k,v] of Object.entries(attrs)) n.setAttribute(k,v);
    parent.append(n);
    return n;
  };
  let flow, sites, source;
  function paint() {
    if (!flow) return;
    flow.replaceChildren();
    for (const [s,t] of model.get("arrows")) {
      if (!sites[s] || !sites[t]) continue;
      const [x,y] = sites[s], [u,v] = sites[t];
      const dx=u-x, dy=v-y, len=Math.hypot(dx,dy);
      if (!len) continue;
      const bend=Math.min(80, Math.max(34, len*.32));
      const a=(x+u)/2+dy*bend/len, b=(y+v)/2-dx*bend/len;
      const r=14/Math.hypot(u-a,v-b), X=u+(a-u)*r, Y=v+(b-v)*r;
      node("path", {class:"octk-flow", d:`M${x} ${y} Q${a} ${b} ${X} ${Y}`,
                    stroke:"#743baf", "stroke-width":3, fill:"none"}, flow);
      node("path", {d:"M0 0 L-10 -5 L-10 5 Z",fill:"#743baf",
                    transform:`translate(${X} ${Y}) rotate(${Math.atan2(Y-b,X-a)*180/Math.PI})`},flow);
    }
  }
  function draw() {
    el.replaceChildren();
    source=null; flow=null;
    const scene=model.get("scene");
    if (!scene.svg) return;
    sites=scene.sites;
    const svg=new DOMParser().parseFromString(scene.svg,"image/svg+xml").documentElement;
    const {width,height}=svg.viewBox.baseVal;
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
    flow=node("g", {"pointer-events":"none"},svg);
    for (const [id,[x,y]] of Object.entries(sites)) {
      const label=(id.includes("-")?"Bond ":"Atom ")+id;
      const c=node("circle",{cx:x,cy:y,r:15,fill:"#07888b","fill-opacity":.1,stroke:"#07888b",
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
    substrate = w.Text(description="SMILES", value="CCBr", continuous_update=False)
    reagent = w.Combobox(description="Reagent", value="NaOH", options=sorted(_donors), continuous_update=False)
    second = w.Text(description="Partner", placeholder="Optional SMILES", continuous_update=False)
    solvent = w.Text(description="Solvent", continuous_update=False)
    faces = w.Checkbox(description="Enumerate faces", indent=False)
    extra = w.Accordion(children=[w.VBox([w.HBox([second, solvent]), shared["structure_picker"](second), faces])],
                        selected_index=None)
    extra.set_title(0, "Partner and conditions")
    load = w.Button(description="Load arrows")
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

    def reset():
        nonlocal epoch
        epoch += 1
        text.value = product.value = ""
        feedback.value = result.value = heading.value = ""
        advance.disabled = compare.disabled = check.disabled = True
        if canvas is not None:
            canvas.scene = {}
            canvas.arrows = []

    def show_step():
        nonlocal mol
        reset()
        if not steps:
            return
        step = steps[index]
        mol = _mapped(step)
        labels = ", ".join(f"{s}: {name}" for s, name in _sites(mol).items())
        heading.value = (f"<b>Step {index+1}/{len(steps)} · {escape(step.action)}</b> "
                         f"({len(step.transfers)} pairs)<br>{escape(step.before)}<br>{escape(labels)}")
        check.disabled = False
        if canvas is not None:
            canvas.scene = dict(_scene(mol), epoch=epoch)

    def select(change):
        nonlocal steps, index
        index = 0
        steps = []
        if paths.value is not None:
            frame = report["steps"]
            steps = list(frame[frame.path == paths.value].itertuples())
        show_step()

    def invalidate(change=None):
        nonlocal report, steps
        paths.options = ()
        steps = []
        report = None
        reset()
        notes.value = "Load arrows for the edited inputs."

    def start(_):
        nonlocal report
        invalidate()
        try:
            report = generate_mechanism(substrate.value.strip(), reagent.value.strip(), show=False,
                                        solvent=solvent.value.strip(), second=second.value.strip() or None,
                                        enumerate_faces=faces.value)
            options = []
            if not report["steps"].empty:
                for number, group in report["steps"].groupby("path"):
                    if group.verified.all() and group.electrons_per_arrow.eq(2).all():
                        row = group.iloc[0]
                        options.append((f"{number} · {row.mechanism} · {row.rank}", int(number)))
            notes.value = escape(" ".join(report["notes"]))
            if not options:
                feedback.value = "No verified two-electron path available for these inputs."
                return
            paths.options = options
            paths.value = options[0][1]
        except (ValueError, RuntimeError, KeyError) as exc:
            invalidate()
            feedback.value = escape(str(exc))

    def edit(change):
        advance.disabled = compare.disabled = True
        feedback.value = result.value = ""
        if steps:
            try:
                arrows = _parse(text.value, _sites(mol))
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
            show_step()

    def validate(_):
        if steps:
            try:
                message = _check(steps[index], mol, _parse(text.value, _sites(mol)))
                advance.disabled = index + 1 == len(steps)
                compare.disabled = not advance.disabled
                if not compare.disabled:
                    message += " Path complete. Compare candidate products only; omit balance species."
                feedback.value = escape(message)
                if not advance.disabled:
                    feedback.value += "<br>Next intermediate:<br>" + _scene(_mapped(steps[index+1]))["svg"]
            except ValueError as exc:
                feedback.value = escape(str(exc))

    def next_step(_):
        nonlocal index
        if not advance.disabled:
            index += 1
            show_step()

    def finish(_):
        if not compare.disabled:
            try:
                result.value = escape(_compare(product.value, report["candidates"].iloc[paths.value-1].products))
            except ValueError as exc:
                result.value = escape(str(exc))

    for field in substrate, reagent, second, solvent, faces:
        field.observe(invalidate, "value")
    paths.observe(select, "value")
    text.observe(edit, "value")
    product.observe(lambda _: setattr(result, "value", ""), "value")
    if canvas is not None:
        canvas.on_msg(clicked)
    load.on_click(start)
    undo.on_click(lambda _: setattr(text, "value", text.value.rpartition(";")[0].strip()))
    clear.on_click(clear_step)
    check.on_click(validate)
    advance.on_click(next_step)
    compare.on_click(finish)
    start(None)
    return w.VBox([
        w.HTML("<b>Curved arrow practice</b> · Match a verified two-electron replay. "
               "Other mechanisms are not assessed."),
        w.HBox([substrate, reagent, load]), w.VBox([shared["structure_picker"](substrate), extra]), paths, heading,
        w.HTML("Click a lone-pair atom or bond, then the receiving atom or existing bond. "
               "For new bonds aim at the acceptor. Or type zero-based source&gt;target pairs "
               "separated by ; (bonds: i-j). Submit all simultaneous arrows together."),
        canvas if canvas is not None else w.HTML("Text mode · use the indexed sites above."),
        text, w.HBox([undo, clear, check, advance]), feedback, w.HBox([product, compare]), result, notes,
        shared["structure_picker"](product),
    ]).add_class("octk-arrow-editor")
