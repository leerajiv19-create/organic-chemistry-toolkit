"""Review an exam one part at a time, then calculate and export a worked key."""

from base64 import b64encode
from html import escape

from rdkit import Chem

from ._answer_key import _Part, _pdf, _summary


def _paper_view(w, field, select, button, line, problem):
    add = button("Add Problem text", "plus")
    clear = button("Clear paper", "trash")
    choose = select("Exam part", [])
    label = field(w.Text, "Part label")
    draft = field(w.Textarea, "Part inputs", rows=6)
    for control in (choose, draft):
        control.layout.width = "98%"
    status, totals, link = w.HTML(), w.HTML(), w.HTML()
    redraws, result = w.VBox(), w.VBox()
    use = button("Use Problem text", "arrow-up")
    redraw = button("Preview inputs", "eye")
    review = button("Confirm inputs", "check")
    exclude = button("Exclude part", "minus")
    next_part = button("Next part", "arrow-right")
    solve = button("Solve reviewed", "calculator", True)
    export = button("Build answer PDF", "file-pdf-o")
    editor = w.VBox([choose, label, draft, line(use, redraw),
                     redraws, line(review, exclude, next_part), result])
    parts = []
    updating = False

    def preview_inputs(*_):
        from ._problem import _parse_problem, _reaction_inputs, _structure
        from ._reaction_view import _drawing
        images = []
        rows = draft.value.splitlines()
        if any(row.partition(":")[0].strip().lower() == "reagent" for row in rows):
            try:
                destination, data = _parse_problem(draft.value)
                if destination == "Reactions":
                    from .core import molecule
                    fields = _reaction_inputs(data)
                    for i, key in enumerate(("substrate", "second"), 1):
                        if fields[key] is not None:
                            png = _drawing(molecule(fields[key]), f"Input {i}", True)
                            images.append(w.Image(value=png, format="png"))
                    redraws.children = (line(*images),)
                    return
            except (ValueError, RuntimeError, OverflowError) as exc:
                images = [w.HTML(escape(str(exc)))]
        if len(rows) == 1 and draft.value.count(">>") == 1:
            stock, target = draft.value.split(">>")
            rows = ["Stock: " + stock.replace(".", ";"), "Target: " + target]
        for row in rows:
            key, _, values = row.partition(":")
            if key.strip().lower() not in {"substrate", "partner", "partners", "structures", "starts",
                                           "stock", "target", "candidates"}:
                continue
            for i, value in enumerate(values.split(";"), 1):
                value = value.strip()
                if not value or value in ("?", "-") or value.lower().startswith("formula:"):
                    continue
                if len(images) >= 12:
                    images.append(w.HTML("Preview limited to 12 inputs."))
                    break
                name = f"{key.strip()} {i}"
                try:
                    with Chem.rdBase.BlockLogs():
                        _structure(value)
                        png = _drawing(Chem.MolFromSmiles(value), name, True)
                    images.append(w.Image(value=png, format="png"))
                except (ValueError, RuntimeError):
                    images.append(w.HTML(escape(name) + ": check SMILES."))
        redraws.children = (line(*images),) if images else ()

    def refresh(index, *, redraw=True):
        nonlocal updating
        updating = True
        try:
            choose.options = [(f"{i+1} · {p.label} · {p.state}", i) for i, p in enumerate(parts)]
            choose.index = index if parts else None
        finally:
            updating = False
        if redraw:
            show()

    def summary():
        totals.value = escape(_summary(parts)) if parts else ""
        solve.disabled = not any(p.state == "Reviewed" for p in parts)
        export.disabled = not parts
        link.value = ""

    def show(*_):
        nonlocal updating
        if updating:
            return
        editor.layout.display = "" if parts else "none"
        if choose.value is None:
            redraws.children = result.children = ()
            label.value = draft.value = ""
            return
        part = parts[choose.value]
        updating = True
        try:
            label.value, draft.value = part.label, part.draft
        finally:
            updating = False
        preview_inputs()
        result.children = ((w.HTML("<div style='white-space:pre-wrap'>" +
                                   escape(part.explanation) + "</div>"),
                            *(w.Image(value=png, format="png") for png in part.figures))
                           if part.explanation else ())
        exclude.description = "Restore part" if part.state == "Excluded" else "Exclude part"
        next_part.disabled = len(parts) < 2
        status.value = escape(part.state)

    def edit(*_):
        if updating or choose.value is None:
            return
        part = parts[choose.value]
        part.edit(label.value, draft.value)
        result.children = redraws.children = ()
        summary()
        status.value = "Edited · confirm inputs again."
        exclude.description = "Exclude part"
        # Refresh the selector without replacing the text under the cursor.
        refresh(choose.value, redraw=False)

    def reset(_):
        parts.clear()
        refresh(None)
        summary()
        status.value = ""

    def append(_):
        parts.append(_Part(0, f"Part {len(parts)+1}", "", problem.value))
        refresh(len(parts)-1)
        summary()

    def confirm(action):
        i = choose.value
        part = parts[i]
        if action is exclude:
            part.reset("Review" if part.state == "Excluded" else "Excluded")
        else:
            try:
                part.review()
            except (ValueError, RuntimeError, OverflowError) as exc:
                status.value = escape(str(exc))
                return
        refresh(i)
        summary()

    def calculate(_):
        selected = next(i for i, p in enumerate(parts) if p.state == "Reviewed")
        for part in parts:
            part.run()
        refresh(selected)
        summary()

    def download(_):
        link.value = ""
        try:
            payload = b64encode(_pdf(parts)).decode("ascii")
            link.value = (f'<a download="worked-answers.pdf" href="data:application/pdf;base64,{payload}">'
                          "Download worked answers</a>")
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            status.value = escape(str(exc))

    choose.observe(show, "value")
    for control in (label, draft):
        control.observe(edit, "value")
    next_part.on_click(lambda _: setattr(choose, "index", (choose.index+1) % len(parts)))
    use.on_click(lambda _: setattr(draft, "value", problem.value))
    redraw.on_click(preview_inputs)
    for control, callback in ((clear, reset), (add, append), (review, confirm),
                              (exclude, confirm), (solve, calculate), (export, download)):
        control.on_click(callback)
    summary()
    show()
    panel = w.Accordion(children=[w.VBox([
        w.HTML("Enter one question in <b>Problem text</b> or load an example. Click <b>Add Problem text</b>, "
               "check the structures and confirm the inputs. Repeat for each question, then click <b>Solve reviewed</b>. "
               "Calculated means the model ran, not that the answer is verified."),
        line(add, clear), totals, status, editor,
        line(solve, export, link)])], selected_index=None)
    panel.set_title(0, "Worked exam answers")
    return panel
