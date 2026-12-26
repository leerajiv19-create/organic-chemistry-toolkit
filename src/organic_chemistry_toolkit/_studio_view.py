"""Reaction reviews and PDF reports for Synthesis Studio."""

from io import BytesIO
from textwrap import wrap

from rdkit import Chem
from rdkit.Chem import Draw

from ._route_view import _guidance
from .puzzles import _predict, _profiles, reaction_registry
from .route_planner import _cautions


def _review(step):
    inputs = tuple(filter(None, (step.substrate, step.partner)))
    rows, _ = _predict(step.substrate, step.reagent, step.partner, **step.settings)
    other = list(dict.fromkeys(" + ".join(group) for group, *_ in rows if group != step.products))
    conditions = reaction_registry.get(step.template, {}).get("conditions", "")
    lines = [f"{step.template} · {step.rank}", step.reason]
    if "solvent" in step.settings:
        solvent, temp = step.settings["solvent"], step.settings["temperature"]
        lines.insert(0, " · ".join(filter(None, [solvent, f"{temp:g} °C" if temp is not None else ""])))
    if conditions and step.reagent not in _profiles and conditions != step.reason:
        lines.append(conditions)
    lines += list(_cautions(step.template, inputs))
    if len(step.products) > 1:
        lines.append("Formed together: " + " + ".join(step.products))
    if other:
        lines.append("Other candidate sets: " + "; ".join(other))
    lines.append(_guidance(step.template, step.product))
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
