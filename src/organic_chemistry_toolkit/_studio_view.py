"""Linear projection and reports for the shared Studio project."""

from io import BytesIO
from textwrap import wrap

from rdkit import Chem
from rdkit.Chem import Draw

from ._route_view import _guidance
from ._scheme_graph import _validate
from ._dashboard_fields import _fields
from .puzzles import _predict, _profiles, reaction_registry
from .route_planner import _cautions


def _linear(w, project, picture, edit, draw):
    """Render every edge once. Repeated nodes share the very same field."""
    edges = project["arrows"]
    molecules = project["nodes"]
    operations = sorted(set(_profiles) | set(reaction_registry), key=str.casefold)
    cards = {}
    rows = []
    current = []
    last = None
    referenced = set()

    def field(label, value, update, *, options=None, placeholder=""):
        cls = w.Text if options is None else w.Combobox
        args = {} if options is None else dict(options=options, ensure_option=False)
        item = cls(description=label, value=value, continuous_update=False, placeholder=placeholder,
                   style={"description_width": "initial"}, layout=w.Layout(width="205px"), **args)
        item.observe(lambda change: update(change.new.strip()), "value")
        return item

    def card(j):
        if j not in cards:
            preview = w.HTML()
            def change(s):
                edit("node", j, s)
                preview.value = picture(s)
            s = molecules[j][0]
            text = field(f"M{j+1}", s, change, placeholder="SMILES or ?")
            preview.value = picture(s)
            button = w.Button(description=f"Draw M{j+1}", icon="pencil")
            button.on_click(lambda _: draw(text))
            cards[j] = w.VBox([preview, text, button], layout=w.Layout(min_width="210px"))
        return cards[j]

    def operation(i):
        edge = edges[i]
        b = edge[1]
        reagent = field(f"A{i+1}", edge[3], lambda s: edit("op", i, s), options=operations)
        reagent.tooltip = _fields["Synthesis Studio"]["Operation"]
        solvent, temp = edge[4:] or ("", "")
        medium = field("Solvent", solvent, lambda s: edit("solvent", i, s))
        heat = field("°C", temp, lambda s: edit("temp", i, s))
        conditions = w.Accordion(children=[w.VBox([medium, heat])], selected_index=0 if solvent or temp else None)
        conditions.set_title(0, "Conditions")
        arrow = w.HTML('<div style="color:#00766d;font-size:28px;text-align:center">⟶</div>')
        if b is not None and (any(e[2] == b for e in edges)
                              or sum(e[:2].count(b) for e in edges) > 1):
            partner = [w.HTML(f"<b>+ M{b+1}</b> · linked input")]
        else:
            if b is not None:
                referenced.add(b)
            text = field(f"Partner {i+1}", molecules[b][0] if b is not None else "",
                         lambda s: edit("partner", i, s), placeholder="Optional SMILES")
            text.tooltip = _fields["Synthesis Studio"]["Partner"]
            button = w.Button(description=f"Draw partner {i+1}")
            button.on_click(lambda _: draw(text))
            partner = [text, button]
        return w.VBox([reagent, arrow, *partner, conditions], layout=w.Layout(width="220px", min_width="220px"))

    def strip(items):
        return w.HBox(items, layout=w.Layout(width="100%", overflow="auto", align_items="center"))

    for i in _validate(project):
        a, _, c = edges[i][:3]
        if last != a:
            if current:
                rows.append(strip(current))
            current = [card(a)]
        current.extend([operation(i), card(c)])
        last = c
    if current:
        rows.append(strip(current))
    other = [card(j) for j in range(len(molecules)) if j not in cards and j not in referenced]
    if other:
        rows.append(strip(other))
    return tuple(rows)


def _review(step):
    inputs = tuple(filter(None, (step.substrate, step.partner)))
    rows, _ = _predict(step.substrate, step.reagent, step.partner, **step.settings)
    other = list(dict.fromkeys(" + ".join(group) for group, *_ in rows if group != step.products))
    conditions = reaction_registry.get(step.template, {}).get("conditions", "")
    lines = [f"{step.template} · {step.rank}", step.reason]
    if step.settings:
        solvent, temp = step.settings["solvent"], step.settings["temperature"]
        lines.insert(0, " · ".join(filter(None, [solvent, f"{temp:g} °C" if temp is not None else ""])))
    if conditions and step.reagent not in _profiles and conditions != step.reason:
        lines.append(conditions)
    lines += list(_cautions(step.template, inputs))
    if len(step.products) > 1:
        lines.append("Formed together: " + " + ".join(step.products))
    if other:
        lines.append("Other candidate sets: " + "; ".join(other))
    lines.append(_guidance(step.template))
    return [text for text in lines if text]


def _pdf(steps, reviews, notes):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_pdf import PdfPages

    out = BytesIO()
    with PdfPages(out, metadata={"Title": "Synthesis Studio"}) as doc:
        for step, review in zip(steps, reviews):
            def page():
                fig = Figure(figsize=(11, 8.5))
                fig.text(.06, .93, f"Synthesis Studio    /    Step {step.step} of {len(steps)}",
                         color="#006f68", size=16, weight="bold")
                return fig

            fig = page()
            for x, s in ((.04, step.substrate), (.63, step.product)):
                ax = fig.add_axes([x, .55, .33, .32])
                ax.imshow(Draw.MolToImage(Chem.MolFromSmiles(s), size=(640, 450)))
                ax.axis("off")
            ax = fig.add_axes([.36, .57, .28, .3])
            ax.axis("off")
            ax.annotate("", (.99, .48), (.01, .48), arrowprops={"arrowstyle": "->", "lw": 2})
            ax.text(.5, .55, "\n".join(wrap(step.reagent, 26)), ha="center", parse_math=False)
            if step.partner:
                partner = fig.add_axes([.41, .51, .18, .18])
                partner.imshow(Draw.MolToImage(Chem.MolFromSmiles(step.partner), size=(370, 220)))
                partner.axis("off")
            y = .46
            equation = " + ".join(filter(None, (step.substrate, step.partner))) + " → " + step.product
            for value in (equation, *review, *notes):
                for line in wrap(value, 102, break_on_hyphens=False):
                    if y < .06:
                        doc.savefig(fig)
                        fig.clear()
                        fig, y = page(), .86
                    fig.text(.06, y, line, family="DejaVu Sans Mono", size=10, parse_math=False)
                    y -= .026
                y -= .012
            doc.savefig(fig)
            fig.clear()
    return out.getvalue()
