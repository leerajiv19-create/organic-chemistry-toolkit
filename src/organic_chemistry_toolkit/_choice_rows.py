"""Blank product boxes with an adjacent printed E1/E2/SN1/SN2 menu."""

import re

import numpy as np

from ._drawing_reader import _arrows
from ._reaction_rows import _bands, _texts, _tight


def _labels(image):
    if image is None:
        return set()
    return {s.replace("℃", "°C") for s in _texts(image)}


def _conditions(upper, lower):
    """Match both sides of the arrow; never infer a reagent from the substrate."""
    possibilities = set()
    temperatures = {match[1] for text in lower if (match := re.search(r"(-?\d+)°?C$", text))}
    if len(temperatures) > 1:
        return "", "", ""
    for top in upper:
        for bottom in lower:
            temp = ""
            match = re.fullmatch(r"(?:(.*),)?(-?\d{1,3})°C", bottom)
            if match:
                bottom, temp = match[1] or "", match[2]
            if top == "KCN" and bottom == "ethanol-water":
                possibilities.add(("KCN", "ethanol-water", temp))
            elif top == "NaOC2H5" and bottom in {"C2H5OH", "C{2H5OH"}:
                possibilities.add(("NaOEt", "EtOH", temp))
            elif top == "KOC(CH3)3" and bottom == "(CH3)3COH":
                possibilities.add(("KOtBu", "tBuOH", temp))
            elif top == "C2H5OH" and not bottom and temp:
                possibilities.add(("EtOH", "EtOH", temp))
    return possibilities.pop() if len(possibilities) == 1 else ("", "", "")


def _condensed(labels):
    groups = {"CH3": "C", "(CH3)2CH": "CC(C)", "(CH3)3C": "CC(C)(C)"}
    return {groups[m[1]] + m[2] for s in labels
            if (m := re.fullmatch(r"(CH3|\(CH3\)2CH|\(CH3\)3C)-?(Cl|Br|I)", s))}


def _substrate(image):
    from ._bromide_geometry import _bromide_geometry
    from ._tosylate_geometry import _tosylate_geometry

    labels = _condensed(_labels(image))
    if labels:
        enlarged = image.resize((2*image.width, 2*image.height))
        return next(iter(labels)) if len(labels) == 1 and labels == _condensed(_labels(enlarged)) else ""
    return _tosylate_geometry(image) or _bromide_geometry(image)


def _choice_rows(image):
    from ._boxed_rows import _boxes

    if max(image.size) > 2400:
        return
    ink = np.asarray(image.convert("L")) < 155
    boxes = list(_boxes(ink, edge_fraction=.98))
    if not 2 <= len(boxes) <= 20:
        return
    arrows = list(_arrows(ink))
    layouts = []
    for left, top, right, bottom in boxes:
        aligned = [(y, x) for y, x in arrows if top < y.start < y.stop < bottom
                   and 0 < left-x.stop < (x.stop-x.start)*.5]
        if len(aligned) != 1:
            continue
        y, x = aligned[0]
        h = y.stop-y.start
        if not 7 <= h <= 18 or x.start < 100 or right >= image.width-50:
            continue
        band = slice(max(0, y.start-48), y.start+58)
        menu = _tight(image, ink, slice(right+1, image.width), band, 4)
        if menu is None or _labels(menu) != {"E1E2SN1SN2"}:
            continue
        spans = _bands(ink[band, :x.start].any(0), 10)
        if len(spans) < 2 or spans[0].stop-spans[0].start > 4*h:
            continue
        # Do not discard a left-hand reaction partner as if it were a row label.
        label = _tight(image, ink, spans[0], band, 3)
        if label is None or not any(re.fullmatch(r"\([A-Za-z]\)", s) for s in _labels(label)):
            continue
        molecule = _tight(image, ink, slice(spans[1].start, x.start), band, 10)
        above = _tight(image, ink, x, slice(band.start, y.start), 3)
        below = _tight(image, ink, x, slice(y.stop, band.stop), 3)
        if molecule and above and below:
            layouts.append((image.crop((0, min(top, band.start), image.width, max(bottom, band.stop))),
                            molecule, above, below))
    if len(layouts) < 2:
        return
    for view, molecule, above, below in layouts:
        upper, lower = _labels(above), _labels(below)
        if any(s.startswith("KOC(") for s in upper) and "KOC(CH3)3" not in upper:
            upper |= _labels(above.resize((above.width*3//2, above.height*3//2)))
        reagent, medium, temperature = _conditions(upper, lower)
        view.info["choice_row"] = True
        view.info["row_temperature"] = temperature
        note = "Check the printed E1, E2, SN1 and SN2 choices. " + " / ".join(sorted(upper))
        note += " · " + " / ".join(sorted(lower))
        try:
            smiles = _substrate(molecule)
        except (ValueError, OSError, RuntimeError, ImportError):
            smiles = ""
        yield view, molecule, smiles, (reagent, medium, ""), note
