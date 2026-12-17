"""Review an exam one part at a time, then calculate and export a worked key."""

from base64 import b64encode
from html import escape
from io import BytesIO

from rdkit import Chem

from ._answer_key import _Part, _pdf, _summary
from ._exam_sheet import _index_pdf
from ._spectrum_image import _page


def _paper_view(w, field, select, button, line, problem):
    upload = w.FileUpload(description="Exam PDF", accept=".pdf", multiple=False)
    scan = button("Scan paper", "search", True)
    scan.disabled = True
    first = field(w.BoundedIntText, "First page", min=1, max=1, value=1)
    last = field(w.BoundedIntText, "Last page", min=1, max=1, value=1)
    for control in (first, last):
        control.layout.width = "175px"
    add = button("Add Problem text", "plus")
    clear = button("Clear paper", "trash")
    choose = select("Exam part", [])
    label = field(w.Text, "Part label")
    draft = field(w.Textarea, "Part inputs", rows=6)
    for control in (choose, draft):
        control.layout.width = "98%"
    prompt, status, totals, link = w.HTML(), w.HTML(), w.HTML(), w.HTML()
    preview, redraws, result = w.VBox(), w.VBox(), w.VBox()
    original = w.Accordion(children=[w.VBox()], selected_index=None)
    original.set_title(0, "Inspect original page")
    use = button("Use Problem text", "arrow-up")
    redraw = button("Preview inputs", "eye")
    review = button("Confirm inputs", "check")
    exclude = button("Exclude part", "minus")
    next_part = button("Next part", "arrow-right")
    solve = button("Solve reviewed", "calculator", True)
    export = button("Build answer PDF", "file-pdf-o")
    editor = w.VBox([choose, prompt, preview, original, label, draft, line(use, redraw),
                     redraws, line(review, exclude, next_part), result])
    parts, scanned = [], []
    data = b""
    updating = False

    def preview_inputs(*_):
        from ._reaction_view import _drawing
        from ._problem import _structure
        images = []
        rows = draft.value.splitlines()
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
            choose.options = [(f"{i+1} · " + (f"p{p.page} · " if p.page else "") +
                               f"{p.label} · {p.state}", i) for i, p in enumerate(parts)]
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

    def inspect(*_):
        content = original.children[0]
        content.children = ()
        if original.selected_index is None or choose.value is None:
            return
        page = parts[choose.value].page
        if page:
            try:
                image = _page(data, page)
                image.thumbnail((1100, 1500))
                stream = BytesIO()
                image.save(stream, "PNG")
                content.children = (w.Image(value=stream.getvalue(), format="png"),)
            except (ValueError, RuntimeError, OSError) as exc:
                content.children = (w.HTML(escape(str(exc))),)

    def show(*_):
        nonlocal updating
        if updating:
            return
        editor.layout.display = "" if parts else "none"
        if choose.value is None:
            preview.children = redraws.children = result.children = original.children[0].children = ()
            prompt.value = label.value = draft.value = ""
            return
        part = parts[choose.value]
        updating = True
        try:
            label.value, draft.value = part.label, part.draft
        finally:
            updating = False
        prompt.value = escape(part.prompt)
        preview.children = (w.Image(value=part.preview, format="png"),) if part.preview else ()
        preview_inputs()
        original.layout.display = "" if part.page else "none"
        inspect()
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
        nonlocal data
        parts.clear()
        scanned.clear()
        data = b""
        upload.value = ()
        upload.disabled = False
        scan.disabled = True
        first.max = last.max = 1
        refresh(None)
        summary()
        status.value = ""

    def load(change):
        nonlocal data
        if not change.new:
            return
        try:
            raw = bytes(change.new[0]["content"])
            if not raw.lstrip().startswith(b"%PDF-") or len(raw) > 64_000_000:
                raise ValueError("Choose a PDF under 64 MB.")
            pages = _index_pdf(raw)
            if not pages:
                raise ValueError("No pages found.")
            data = raw
            first.max = last.max = len(pages)
            first.value, last.value = 1, len(pages)
            scan.disabled = False
            upload.disabled = True
            status.value = f"{len(pages)} pages. Choose a range, then Scan paper."
        except (ValueError, RuntimeError, ImportError, OSError) as exc:
            upload.value = ()
            status.value = escape(str(exc))

    def scan_pages(_):
        from ._paper_scan import _scan
        pending = [n for n in range(first.value, last.value+1) if n not in scanned]
        if not pending:
            status.value = "Choose a range containing unscanned pages."
            return
        scan.disabled = True
        start = len(parts)
        try:
            for n in pending:
                status.value = f"Reading page {n} of {last.value}…"
                try:
                    rows = list(_scan(data, n))
                    note = "No recognized parts. Inspect this page and enter inputs or exclude it."
                except Exception as exc:
                    rows = []
                    note = f"Page scan failed: {exc}. Inspect manually."
                parts.extend(_Part(n, *row) for row in rows or [("Inspect page", note, "", b"")])
                scanned.append(n)
            selected = parts[start]
            parts.sort(key=lambda p: p.page or 101)
            scanned.sort()
            refresh(next(i for i, p in enumerate(parts) if p is selected))
            summary()
            status.value = f"Scanned {len(scanned)} of {last.max} pages. Check for missed or duplicate parts."
        finally:
            scan.disabled = False

    def append(_):
        parts.append(_Part(0, f"Manual {len(parts)+1}", "Added from Problem text.", problem.value))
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
            payload = b64encode(_pdf(parts, scanned)).decode("ascii")
            link.value = (f'<a download="worked-answers.pdf" href="data:application/pdf;base64,{payload}">'
                          "Download worked answers</a>")
        except (ValueError, RuntimeError, OSError, ImportError) as exc:
            status.value = escape(str(exc))

    original.observe(inspect, "selected_index")
    upload.observe(load, "value")
    choose.observe(show, "value")
    for control in (label, draft):
        control.observe(edit, "value")
    next_part.on_click(lambda _: setattr(choose, "index", (choose.index+1) % len(parts)))
    use.on_click(lambda _: setattr(draft, "value", problem.value))
    redraw.on_click(preview_inputs)
    for control, callback in ((scan, scan_pages), (clear, reset), (add, append), (review, confirm),
                              (exclude, confirm), (solve, calculate), (export, download)):
        control.on_click(callback)
    summary()
    show()
    panel = w.Accordion(children=[w.VBox([
        w.HTML("Scan an exam or add a reaction, labelled spectra, stock.stock&gt;&gt;target scheme or Task "
               "from Problem text below. Check every part against "
               "the paper. Correct inputs, exclude duplicates and confirm each part before solving. "
               "Calculated means the model ran, not that the answer is verified."),
        line(upload, first, last, scan), line(add, clear), totals, status, editor,
        line(solve, export, link)])], selected_index=None)
    panel.set_title(0, "Worked exam answers")
    return panel
