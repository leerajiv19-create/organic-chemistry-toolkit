"""Notebook controls for prediction-first assessments."""

import json
from base64 import b64encode
from copy import deepcopy
from html import escape

from ._blind import _json, _lines, _lock, _pdf, _recheck, _score, _unpack
from .prediction import _profiles


def _download(label, filename, data, mime="application/json"):
    return (f'<a download="{filename}" href="data:{mime};base64,{b64encode(data).decode()}">'
            f'{label}</a>')


def _blind_view(w, shared, field, button, line):
    source = field(w.Text, "Question ID", placeholder="Source, problem and part")
    substrate = field(w.Text, "Substrate", value="CCBr")
    reagent = field(w.Combobox, "Reagent", options=sorted(_profiles), value="NaOH", ensure_option=False)
    second = field(w.Text, "Partner", placeholder="Optional second reactant SMILES")
    solvent = field(w.Text, "Solvent", value="water")
    temperature = field(w.Text, "Temp (°C)", value="20")
    formula = field(w.Text, "Product formula", placeholder="Only if supplied by the question")
    stereo = w.Checkbox(description="Grade exact stereo", value=True, indent=False)
    major = w.Checkbox(description="Grade favored set", value=False, indent=False)
    lock = button("Lock prediction", "lock", True)
    grade = button("Compare with key", "check", True)
    new = button("New question", "plus")
    export = button("Build assessment PDF", "file-pdf-o")
    key = field(w.Textarea, "Expected groups", rows=3, placeholder="One group per line; join co-products with .")
    message, report, downloads, archive = (w.HTML() for _ in range(4))
    picker = shared["structure_picker"]
    inputs = w.VBox([source, substrate, picker(substrate), reagent, second, picker(second),
                     line(solvent, temperature), formula, line(stereo, major), lock])
    answer = w.VBox([w.HTML("Enter the key only after saving your prediction. Use one line per "
                             "alternative and a dot between co-products. Include both members of a racemate."),
                     key, grade])
    body = w.VBox()
    history = []
    saved = field(w.Textarea, "Saved assessments", rows=3, placeholder="Paste the downloaded assessments.json")
    rerun = button("Recheck saved predictions", "repeat")
    comparison = w.HTML()

    def recheck(_):
        try:
            if len(saved.value) > 2_000_000:
                raise ValueError("Use a smaller batch (maximum two million characters).")
            records = json.loads(saved.value)
            if not isinstance(records, list) or not 1 <= len(records) <= 50:
                raise ValueError("Supply 1–50 graded assessments.")
            reports = [_recheck(record) for record in records]
        except (TypeError, KeyError, ValueError, AttributeError, IndexError, OverflowError) as exc:
            comparison.value = "Cannot compare: " + escape(str(exc))
            return
        lines = []
        for i, row in enumerate(reports, 1):
            gains, losses = (", ".join(row[k]) or "none" for k in ("gained", "lost"))
            review = "; ".join(row["development_grade"]["categories"]) or "no discrepancies"
            lines.append(f"{row['source'] or i}: gained {gains}; lost {losses}; {review}")
        comparison.value = ("<b>Development comparison · not blind</b><br>" + "<br>".join(map(escape, lines))
                            + "<br>" + _download("Download comparison", "development.json", _json(reports).encode()))

    saved.observe(lambda _: setattr(comparison, "value", ""), "value")
    rerun.on_click(recheck)
    review_panel = w.Accordion(children=[w.VBox([saved, rerun, comparison])], selected_index=None)
    review_panel.set_title(0, "Review previous assessments")
    blob = result = None

    def render():
        report.value = ('<div style="white-space:pre-wrap;overflow-wrap:anywhere">'
                        + escape("\n".join(_lines(blob, result))) + "</div>")
        shared["result_callback"]({"prediction": _unpack(blob), "grade": deepcopy(result)})

    def reset(_=None):
        nonlocal blob, result
        blob = result = None
        key.value = source.value = ""
        report.value = downloads.value = message.value = ""
        body.children = (inputs,)
        shared["result_callback"](None)

    def freeze(_):
        nonlocal blob
        if blob is not None:
            return
        try:
            request = {"substrate": substrate.value.strip(), "reagent": reagent.value.strip(),
                           "second": second.value.strip() or None, "solvent": solvent.value.strip(),
                           "temperature": float(temperature.value) if temperature.value.strip() else None,
                           "product_formula": formula.value.strip()}
            blob = _lock(source.value.strip(), request, stereo=stereo.value, major=major.value)
        except (ValueError, TypeError) as exc:
            message.value = escape(str(exc))
            return
        message.value = "<b>Prediction locked.</b> Save the JSON before opening the answer key."
        downloads.value = _download("Download locked prediction", "prediction.json", blob)
        body.children = (answer, new)
        render()

    def compare(_):
        nonlocal result
        if blob is None or result is not None:
            return
        try:
            result = _score(blob, key.value)
        except ValueError as exc:
            message.value = escape(str(exc))
            return
        message.value = "<b>Assessment recorded.</b> " + escape(result["diagnosis"])
        history.append({"lock": json.loads(blob), "grade": result})
        archive.value = (f"{len(history)} graded in this session · "
                         + _download("Download assessments", "assessments.json", _json(history).encode()))
        body.children = (line(export, new),)
        render()

    def build(_):
        if result is not None:
            downloads.value = (_download("Download locked prediction", "prediction.json", blob) + " · " +
                               _download("Download PDF", "assessment.pdf", _pdf(blob, result), "application/pdf"))

    lock.on_click(freeze)
    grade.on_click(compare)
    export.on_click(build)
    new.on_click(reset)
    reset()
    return w.VBox([w.HTML("<h3>Blind Test Studio</h3>Start with a question you have not checked. "
                          "Choose scoring rules first. The example inputs are editable. "
                          "New question keeps reaction fields for comparison. Session history is local to this widget."),
                   message, downloads, body, archive, report, review_panel])
