"""Collect reviewable Problems drafts from one exam page, without solving them."""

from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import re

import numpy as np

from ._boxed_rows import _base, _boxed_rows
from ._drawing_reader import _printed_readings
from ._exam_arrows import _curved_rows
from ._exam_questions import _questions
from ._exam_sheet import _TOPICS
from ._reaction_rows import _condition, _conditions, _rows, _texts
from ._spectrum_image import _page


_READ_ERRORS = (ValueError, OSError, RuntimeError, ImportError)


def _preview(image):
    crop = image.copy()
    crop.thumbnail((1000, 400))
    out = BytesIO()
    crop.save(out, format="PNG")
    return out.getvalue()


def _form(task, structures):
    if task == "spectra":
        return "Formula: \n1H: \n13C: \nIR: "
    if task == "draw name":
        return "Task: draw name\nName: " + "".join(structures)
    if task == "synthesis":
        return "Task: synthesis\nStructures: \nReagents: "
    if task in {"mechanism", "products"}:
        prefix = "Task: mechanism\n" if task == "mechanism" else ""
        return prefix + "Substrate: \nReagent: "
    if task in _TOPICS:
        return f"Task: {task}\nStructures: " + "; ".join(structures)
    return ""


def _substrate(image, notes):
    readings = _printed_readings(image)
    if len(set(readings)) == 1 and readings[0]:
        return readings[0]
    if len(readings) >= 4:
        from ._bridge_geometry import _confirmed_bridge
        bridge = _confirmed_bridge(image, readings)
        if bridge:
            notes.append("Bridge geometry assumes an upright drawing. Verify the crossing and Br direction.")
            return bridge
    notes.append("Structure readings disagree.")
    return ""


def _ozone_labels(rows):
    """Confirm a repeated solvent from the same page, never copy its workup."""
    labels = {}
    anchors = []
    for _, _, top, bottom, _, _, profile, _ in rows:
        if profile or top is None or bottom is None or top.width < 4 * top.height:
            continue
        readings = _texts(top)
        if not readings or not all(re.fullmatch(r"1[.)]O3,CH2C(?:l2|h|\{)", s) for s in readings):
            continue
        if any(s.endswith("Cl2") for s in readings):
            anchors.append(top)
        else:
            labels[id(top)] = top
    confirmed = set()
    for key, image in labels.items():
        ink = np.asarray(image.convert("L")) < 150
        for ref in anchors:
            if abs(image.width-ref.width) > 3 or abs(image.height-ref.height) > 2:
                continue
            other = np.asarray(ref.convert("L").resize(image.size)) < 150
            # Compare the solvent separately so identical ozone prefixes cannot dominate.
            x = image.width//2
            if all((a ^ b).sum() < .22 * (a | b).sum()
                   for a, b in ((ink, other), (ink[:, x:], other[:, x:]))):
                confirmed.add(key)
                break
    return confirmed


def _reaction(row, major, spans, repeated=False):
    view, molecule, above, below, formula, smiles, profile, evidence = row
    notes = ["Check the drawing, stereochemistry and conditions against the page."]
    boxed = profile is not None
    try:
        if not boxed:
            evidence, profile = _conditions(above, below)
            if repeated and not profile:
                workups = _texts(below)
                if len(workups) == 1:
                    profile = _condition("1)O3,CH2Cl2", workups[0])
                    if profile:
                        notes.append("Repeated ozone label matched another row. Verify CH2Cl2 and the workup.")
        elif profile[0] == "MsCl/base":
            profile = None
            if _base(view):
                profile = ("MsCl/base", "pyridine", "")
    except _READ_ERRORS as exc:
        notes.append(str(exc))
    if evidence:
        notes.append("Printed clues: " + evidence)
    pair = ()
    try:
        if not smiles and spans and not view.info.get("choice_row"):
            from ._diaryl_reader import _diaryl
            smiles = _diaryl(molecule, spans)
        if not smiles and not profile and not boxed:
            from ._paired_drawing import _paired_preview
            from ._paired_geometry import _confirmed_pair
            pair = _paired_preview(molecule, above, below)
            if pair:
                if _confirmed_pair(molecule, above, below, pair):
                    smiles, partner = pair
                    profile = ("Furan [4+2]", "", partner)
                    notes.append("Verify the ring oxygen, methyl branch and cis nitriles.")
                else:
                    notes.append("Possible reactant pair; verify both structures.")
        if not smiles and profile and profile[0] in {"O3/Me2S", "O3/H2O2"}:
            texts = _texts(molecule)
            match = re.fullmatch(r"CH3\(CH2\)([1-9])CH=CH2", texts[0]) if len(texts) == 1 else None
            if match and _texts(molecule.resize((2*molecule.width, 2*molecule.height))) == texts:
                smiles = "C=C" + "C" * (1 + int(match[1]))
                notes.append("Check the repeat count in " + texts[0] + ".")
        if not smiles and not pair and not view.info.get("choice_row"):
            smiles = _substrate(molecule, notes)
    except _READ_ERRORS as exc:
        notes.append(str(exc))
    if not smiles or "." in smiles:
        smiles = ""
        notes.append("Enter one connected substrate.")
    if not profile or not profile[0]:
        notes.append("Enter a supported reagent and any required partner.")
    reagent, solvent, partner = profile or ("", "", "")
    lines = [f"Substrate: {smiles}", f"Reagent: {reagent}"]
    if view.info.get("row_temperature"):
        lines.append("Temperature: " + view.info["row_temperature"])
    for name, value in (("Solvent", solvent), ("Partner", partner), ("Product formula", formula)):
        if value:
            lines.append(f"{name}: {value}")
    if major:
        lines.append("Request: major product")
    return " ".join(notes), "\n".join(lines), _preview(view)


def _scan(data, page):
    """Return (label, prompt, editable draft, PNG crop) records for a 1-based PDF page."""
    if not isinstance(data, bytes) or not data.lstrip().startswith(b"%PDF-"):
        raise ValueError("Choose a PDF to scan.")
    source = _page(data, page, reaction_prompt=True)
    entries = []
    try:
        entries.extend((f"{label} · {task}", prompt, _form(task, structures), b"")
                       for label, task, prompt, structures in _questions(data, page))
    except _READ_ERRORS as exc:
        entries.append(("Text scan incomplete", str(exc), "", b""))
    try:
        for i, (crop, draft) in enumerate(_curved_rows(source), 1):
            entries.append((f"Curved arrows {i}", "Check the donor, acceptor and arrow directions.",
                            draft, _preview(crop)))
    except _READ_ERRORS as exc:
        entries.append(("Arrow scan incomplete", str(exc), "", b""))

    rows = []
    try:
        rows.extend((*row, "", None, "") for row in _rows(source, with_hints=True))
        rows.extend((view, molecule, None, None, "", smiles, profile, note)
                    for view, molecule, smiles, profile, note in _boxed_rows(source))
    except _READ_ERRORS as exc:
        entries.append(("Reaction scan incomplete", str(exc), "", b""))
    major = source.info.get("major_product") or (len(rows) == 1 and source.info.get("single_major"))
    heading = ""
    choices = rows and all(row[0].info.get("choice_row") for row in rows)
    if rows and len(entries) == 1 and (entries[0][0].endswith(" · products")
                                      or choices and "circle the mechanism" in entries[0][1].lower()):
        label, prompt, _, _ = entries.pop()
        heading = f"{label.split(' · ')[0]}: {prompt} Check for any missed rows. "
    spans = source.info.get("reaction_spans") if max(source.size) <= 1800 else None
    # PDFium operations stay on the caller thread. Limit simultaneous MolVec
    # JVMs and preserve the row order used by the drawing review panel.
    try:
        repeated = _ozone_labels(rows) if len(rows) > 1 else set()
    except _READ_ERRORS:
        repeated = set()
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = pool.map(lambda row: _reaction(row, major, spans, id(row[2]) in repeated), rows)
        entries.extend((f"Reaction row {i}", heading + prompt, draft, preview)
                       for i, (prompt, draft, preview) in enumerate(results, 1))
    return entries
