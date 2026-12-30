"""Work only from reviewed inputs. Keep source page pixels out of exports."""

from dataclasses import dataclass
from io import BytesIO
from textwrap import wrap

from rdkit import Chem
from rdkit.Chem import Draw

from ._exam_sheet import _answer_images, _solve
from ._problem import _parse_problem


@dataclass
class _Part:
    page: int
    label: str
    prompt: str
    draft: str
    preview: bytes = b""
    state: str = "Review"
    explanation: str = ""
    figures: tuple = ()

    def edit(self, label, draft):
        if (label, draft) != (self.label, self.draft):
            self.label, self.draft = label, draft
            self.reset()

    def reset(self, state="Review"):
        self.state, self.explanation, self.figures = state, "", ()

    def review(self):
        if not self.label.strip():
            raise ValueError("Give this part a question number or label.")
        _inputs(self.draft)
        self.reset("Reviewed")

    def run(self):
        if self.state != "Reviewed":
            return
        try:
            destination, data = _inputs(self.draft)
            task = destination.lower()
            if destination == "Reactions":
                from ._worked_reaction import _worked_reaction
                report, text, drawings = _worked_reaction(data)
                task = "products"
            elif destination == "Spectroscopy":
                from ._worked_evidence import _spectra_answer
                report, text, drawings = _spectra_answer(data)
            elif destination == "Retrosynthesis":
                from ._worked_evidence import _stock_answer
                report, text, drawings = _stock_answer(data)
            else:
                report, text, drawings = _solve(data)
                task = data["task"].lower()
            limited = (task == "products" and report.get("status") != "no reaction"
                       and (report["candidates"].empty or data.get("request", "").lower() == "major product"
                            and not report.get("major_answer"))
                       or report.get("mechanism_status") == "partial"
                       or task in {"mechanism", "synthesis"} and report["steps"].empty
                       or report.get("limited", False) or report.get("status") in ("partial", "incomplete")
                       or text.startswith("Supply ") or any(s in text for s in (
                           "No exact match", "No supported", "No conformer ranked", "No acidity ranking",
                           "No basicity ranking", "No stability ranking", "No complete stability ranking")))
            figures = list(_figures(drawings, "surface" if report.get("surface_paths") else task))
            if report.get("spectrum_png"):
                figures.append(report["spectrum_png"])
            steps = report["steps"].itertuples() if task == "mechanism" else report.get("worked_steps", ())
            for step in steps:
                if task == "products" and (report["candidates"].iloc[step.path-1].products
                                           not in report["displayed_groups"]):
                    continue
                if step.verified:
                    try:
                        figures.append(_arrow_panel(step))
                    except (ValueError, RuntimeError, IndexError, KeyError):
                        limited = True
                        text += f"\nArrow drawing unavailable for path {step.path}, step {step.step}."
            self.figures = tuple(figures)
            self.explanation = text
            self.state = "Limited" if limited else "Calculated"
        except Exception as exc:
            # One malformed part must not discard the rest of the paper.
            self.reset("Check input")
            self.explanation = str(exc) or type(exc).__name__


def _inputs(draft):
    destination, data = _parse_problem(draft)
    if destination == "Spectroscopy" and not (data.keys() & {"h", "c", "ir", "mass"}):
        raise ValueError("Supply at least one spectrum or exact mass for comparison.")
    if destination not in ("Exam", "Reactions", "Spectroscopy", "Retrosynthesis"):
        raise ValueError("Enter a reaction, Task, labelled spectra or a stock.stock>>target scheme.")
    return destination, data


def _cation_migration(step):
    """Identify a hydride or methyl group migrating to an adjacent carbocation."""
    from ._arrow_editor import _ledger_mol

    for source, sink in getattr(step, "transfers", ()):
        if not isinstance(source, tuple) or not isinstance(sink, tuple):
            continue
        shared = set(source) & set(sink)
        if len(shared) != 1:
            continue
        group, = shared
        donor, = set(source) - shared
        acceptor, = set(sink) - shared
        before = _ledger_mol(step.mapped_before)
        atom = before.GetAtomWithIdx(group)
        if ((atom.GetAtomicNum() == 1 or (atom.GetAtomicNum() == 6 and atom.GetTotalNumHs() == 3))
                and before.GetAtomWithIdx(donor).GetAtomicNum() == 6
                and before.GetAtomWithIdx(acceptor).GetAtomicNum() == 6
                and before.GetAtomWithIdx(acceptor).GetFormalCharge() == 1
                and before.GetBondBetweenAtoms(donor, acceptor)):
            after = _ledger_mol(step.mapped_after)
            if (before.GetBondBetweenAtoms(donor, group) and after.GetBondBetweenAtoms(acceptor, group)
                    and not after.GetBondBetweenAtoms(donor, group)
                    and after.GetAtomWithIdx(donor).GetFormalCharge() == 1):
                return donor, group, acceptor, "H" if atom.GetAtomicNum() == 1 else "CH₃"


def _arrow_panel(step, *, after=False, full=False, animation=None):
    """Recover ledger atom order, including explicit transferred hydrogens."""
    from matplotlib.figure import Figure
    from .mechanisms import _mechanism_figure
    from ._reaction_focus import _mark, _step_focus

    from ._arrow_editor import _ledger_mol

    mol = _ledger_mol(step.mapped_after if after else step.mapped_before)
    layout = getattr(step, "electron_layout_after" if after else "electron_layout", None)
    if layout:
        from rdkit import Chem
        conf = Chem.Conformer(mol.GetNumAtoms())
        conf.Set3D(False)
        for i, (x, y) in enumerate(layout):
            conf.SetAtomPosition(i, (x, y, 0))
        mol.AddConformer(conf)
        mol.SetBoolProp("_fixed_electron_layout", True)
    if not full and step.mechanism in {"hydroboration", "deuteroboration–oxidation"}:
        mol.SetBoolProp("_focus_arrows", True)
    radical = step.electrons_per_arrow == 1
    title = f"Path {step.path}, step {step.step} · {step.electrons_per_arrow} electron(s) per arrow"
    size = (9, 5)
    if after:
        title = f"Path {step.path}, step {step.step} · After transfer"
    migration = _cation_migration(step)
    if migration:
        donor, group, acceptor, label = migration
        _mark(mol, [group], [(acceptor if after else donor, group)])
        if label == "CH₃":
            mol.GetAtomWithIdx(group).SetBoolProp("_migrating_methyl", True)
        mol.GetAtomWithIdx(acceptor).SetBoolProp("_migration_acceptor", True)
        kind = "Hydride" if label == "H" else "Methyl"
        title = (f"After shift: {label}({group}) on C({acceptor}), C({donor}) now positive" if after else
                 f"{kind} shift: C({donor})–{label}({group}) bond pair to C({acceptor})")
    elif full:
        _step_focus(mol, step.transfers, after)
    fig = _mechanism_figure(mol, None if after else step.drawing_arrows, True, title, size, radical,
                            figure=Figure(figsize=size), route_arrows=True, animation=animation)
    out = BytesIO()
    fig.savefig(out, format="png", dpi=115)
    fig.clear()
    return out.getvalue()


def _figures(drawings, task):
    options = Draw.MolDrawOptions()
    options.addAtomIndices = task not in ("mechanism", "synthesis", "arrows", "draw name")
    images = list(_answer_images(drawings, task))
    for offset in range(0, len(images), 2):
        pair = images[offset:offset+2]
        yield Draw.MolsToGridImage([m for m, _ in pair], legends=[s for _, s in pair],
                                   molsPerRow=2, subImgSize=(500, 290), drawOptions=options, returnPNG=True)


def _summary(parts):
    counts = [f"{sum(p.state == state for p in parts)} {state.lower()}" for state in
              ("Calculated", "Limited", "Check input", "Review", "Reviewed", "Excluded")]
    return f"{len(parts)} {'part' if len(parts) == 1 else 'parts'}: " + " · ".join(counts)


def _pdf(parts, pages=()):
    """Use the core Matplotlib PDF backend for searchable text and RDKit figures."""
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    from matplotlib.image import imread

    buffer = BytesIO()
    with PdfPages(buffer, metadata={"Title": "Worked exam answers"}) as doc:
        fig = None
        y = 0
        heading = ""

        def new_page():
            nonlocal fig, y
            if fig is not None:
                doc.savefig(fig)
                fig.clear()
            fig = Figure(figsize=(8.5, 11))
            fig.text(.075, .95, "Organic Chemistry Toolkit   /   Worked exam answers",
                     color="#145f56", weight="bold")
            fig.text(.925, .035, str(doc.get_pagecount()+1), ha="right", size=9)
            y = .91

        def paragraph(value, bold=False):
            nonlocal y
            for line in value.splitlines():
                for piece in wrap(line, 79 if bold else 91, break_on_hyphens=False):
                    if y < (.125 if bold else .075):
                        new_page()
                        if not bold and heading:
                            paragraph(heading + " (continued)", True)
                    fig.text(.075, y, piece, va="top", parse_math=False, usetex=False,
                             fontfamily="DejaVu Sans Mono", fontsize=10 if bold else 9,
                             weight="bold" if bold else "normal", color="#145f56" if bold else "#182837")
                    y -= .021 if bold else .017

        new_page()
        paragraph(_summary(parts))
        if pages:
            paragraph("Pages scanned: " + ", ".join(map(str, pages)))
        paragraph("Check the inputs against each question. "
                  "Calculated means the model ran, not that the answer is verified.")
        for i, part in enumerate(parts, 1):
            y -= .018
            label = " ".join(part.label.split())[:120]
            heading = f"{i}. " + (f"Page {part.page} / " if part.page else "") + label
            paragraph(heading + " - " + part.state, True)
            if part.state in ("Excluded", "Review", "Reviewed"):
                paragraph("No calculation. " + ("Excluded during review." if part.state == "Excluded"
                                                else "Review and run this part."))
                continue
            paragraph(part.draft)
            y -= .008
            paragraph(part.explanation)
            for png in part.figures:
                image = imread(BytesIO(png), format="png")
                height = .78 * (8.5 / 11) * image.shape[0] / image.shape[1]
                if y < height + .075:
                    new_page()
                    paragraph(heading + " (continued)", True)
                ax = fig.add_axes([.075, y-height, .85, height])
                ax.imshow(image)
                ax.set_axis_off()
                y -= height + .007
        doc.savefig(fig)
        fig.clear()
    return buffer.getvalue()
