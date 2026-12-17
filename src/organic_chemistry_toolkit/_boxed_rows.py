"""Read selected labelled arrows leading into empty boxes on upright text PDFs."""
import re

import numpy as np
from scipy import ndimage

from ._drawing_reader import _arrows, _printed_readings
from ._condensed_chiral import _condensed_rows
from ._joined_rows import _joined_rows


def _spans(text, height):
    """PDF points (bottom origin) to 144 dpi raster coordinates (top origin)."""
    count = text.count_rects()
    if count > 500:
        return ()
    spans = []
    for i in range(count):
        a, b, c, d = text.get_rect(i)
        label = "".join(text.get_text_bounded(a, b, c, d).split())
        if label:
            spans.append((2*a, height-2*d, 2*c, height-2*b, label))
    return tuple(spans)


def _alkyl_label(label):
    """Only complete saturated condensed chains with an explicit terminal group."""
    repeat = re.fullmatch(r"CH3\(CH2\)([2-9]|1[0-2])(CH2)?OH", label)
    if repeat:
        return "C" * (1 + int(repeat[1]) + bool(repeat[2])) + "O"
    match = re.fullmatch(r"(CH3|\(CH3\)2CH)((?:CH2){0,12})(OH|MgBr|MgCl|MgI)", label)
    if not match:
        return ""
    end, chain, group = match.groups()
    return ("C" if end == "CH3" else "CC(C)") + "C" * (len(chain)//3) + (
        "O" if group == "OH" else "[Mg]" + group[2:])


def _boxes(ink, edge_fraction=1):
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if count > 5000:
        return
    for y, x in ndimage.find_objects(labels):
        w, h = x.stop-x.start, y.stop-y.start
        if w < 80 or h < 50 or not 1.1 < w/h < 4:
            continue
        box = ink[y, x]
        if (not box[6:-6, 6:-6].any() and all(edge.any(axis=0).mean() >= edge_fraction for edge in
                (box[:4], box[-4:], box[:, :4].T, box[:, -4:].T))):
            yield x.start, y.start, x.stop, y.stop


def _circled_plus(ink):
    """The charge can be a vector symbol missing from the PDF text layer."""
    for y, x in ndimage.find_objects(ndimage.label(ink, np.ones((3, 3)))[0]):
        w, h = x.stop-x.start, y.stop-y.start
        if not (12 <= w <= 20 and abs(w-h) <= 2 and x.start > ink.shape[1]*.65):
            continue
        symbol = ink[y, x]
        center = symbol[h//2-2:h//2+3, w//2-2:w//2+3]
        if (symbol[:2].any() and symbol[-2:].any() and center.all(0).any()
                and center.all(1).any() and center.mean() < .6):
            return True
    return False


def _missed_shafts(image, ink, spans, arrows):
    """Recover short inline halogen rows or an ozone subscript touching the shaft."""
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if count > 5000:
        return
    for y, x in ndimage.find_objects(labels):
        w, h = x.stop-x.start, y.stop-y.start
        if (not 35 <= w <= 250 or not 5 <= h <= 22 or x.start < 150
                or y.start < 60 or ink[y.start-40:y.stop+40, x.stop:].any()
                or any(abs(v.start-y.start) < 30 for v, _ in arrows)):
            continue
        shape = ink[y, x]
        axis = shape.sum(1).argmax()
        if (shape[axis].mean() < .9 or axis < 2 or h-axis < 3
                or not shape[:axis-1, -12:].any() or not shape[axis+2:, -12:].any()
                or shape[:, :6].any(1).sum() > 3):
            continue
        level = y.start+axis
        nearby = [(a, (b+d)/2, c, s) for a, b, c, d, s in spans if abs((b+d)/2-level) < 35]
        if not nearby:
            continue
        above, below = ("".join(s for a, v, c, s in sorted(nearby) if (v < level) == side)
                        for side in (True, False))
        line = "".join(s for a, v, c, s in sorted(nearby))
        if (above, below) == ("1)O3", "2)H2O,H2O2") and min(a for a, *_ in nearby) >= x.start:
            boundary = x.start
            profile = ("O3/H2O2", "", "")
            note = above + " → " + below
        elif (line in {"+Br2+H2O", "+Cl2+H2O"} and w < .045*image.width
              and max(c for a, v, c, s in nearby) < x.start):
            boundary = int(min(a for a, *_ in nearby))-4
            profile = (line[1:4], "water", "")
            note = line
        else:
            continue
        if boundary <= 40 or ink[level-50:level+50, boundary-6:boundary].any():
            continue
        molecule = image.crop((0, level-50, boundary, level+50))
        yield image.crop((0, level-50, x.stop+5, level+50)), molecule, "", profile, note


def _boxed_rows(image):
    from ._choice_rows import _choice_rows
    yield from _choice_rows(image)
    spans = image.info.get("reaction_spans")
    if not spans:
        return

    def read(left, top, right, bottom):
        found = [(a, label) for a, b, c, d, label in spans
                 if left <= (a+c)/2 < right and top <= (b+d)/2 < bottom]
        return "".join(label for _, label in sorted(found))

    ink = np.asarray(image.convert("L")) < 150
    boxes = list(_boxes(ink))
    if len(boxes) > 20:
        return
    arrows = list(_arrows(ink))
    yield from _missed_shafts(image, ink, spans, arrows)
    for left, top, right, bottom in boxes:
        # For a vertical quench the substrate is above the arrow. Do not
        # carry an earlier alcohol or a missing reagent across the page.
        if top >= 170:
            for x, y in _arrows(ink[top-160:top+40, left:right].T):
                shaft = left+x.start
                start = top-160+y.start
                if (not 0 <= 160-y.stop <= 18 or read(left, start, right, top) != "D2O"
                        or not left+30 < shaft < right-30):
                    continue
                label = read(left, start-42, right, start)
                smi = _alkyl_label(label)
                if smi and "[Mg]" in smi:
                    yield (image.crop((left, start-45, right, bottom)),
                           image.crop((left, start-45, right, start)), smi,
                           ("D2O", "", ""), label + " → D2O")
        for y, x in arrows:
            if not (0 <= left-x.stop <= 24 and top < y.start < bottom):
                continue
            above = read(x.start, top, x.stop, y.start)
            below = read(x.start, y.stop, x.stop, bottom+12)
            molecule = image.crop((0, top, x.start, bottom))
            preview = image.crop((0, top, right, bottom+22))
            label = re.sub(r"^[A-Z]\)", "", read(0, top, x.start, bottom))
            if not label and any(0 < a-right < 80 and abs(b-top) < 10 and abs(d-bottom) < 10
                                 and read(right, top, a, bottom) == "+" for a, b, c, d in boxes):
                # Two empty product boxes separated by a plus. Remove only
                # a detached question letter, never an atom label.
                letters = [c for a, b, c, d, s in spans if c < x.start and top <= (b+d)/2 < bottom
                           and re.fullmatch(r"[A-Z]\)", s)]
                start = int(max(letters, default=0)) + 2
                if start >= x.start or ink[top:bottom, start:start+6].any():
                    continue
                molecule = image.crop((start, top, x.start, bottom))
                if (above, below) == ("mCPBA", "benzene"):
                    yield preview, molecule, "", ("mCPBA", "benzene", ""), "mCPBA in benzene"
                if below == "H2O" and (above == "H3O+" or
                        above == "H3O" and _circled_plus(ink[top:y.start, x])):
                    yield preview, molecule, "", ("H2O/H+", "water", ""), "Hydronium in water"
            if (above, below) == ("PCC", "CH2Cl2"):
                smi = _alkyl_label(label)
                if smi.endswith("O"):
                    yield preview, molecule, smi, ("PCC", "CH2Cl2", ""), label + " → PCC in CH2Cl2"
            if (above, below) == ("Mg", "ether") and re.fullmatch(r"CH3(?:CH2){0,12}Br", label):
                smi = "C" * ((len(label)-2)//3) + "Br"
                yield preview, molecule, smi, ("Mg/ether", "ether", ""), label + " → Mg in ether"
            if (above, below) == ("CH3CH2ONa", "CH3CH2OH"):
                match = re.fullmatch(r"\(CH3\)3C(Br|Cl|I)", label)
                if match:
                    yield (preview, molecule, "CC(C)(C)" + match[1], ("NaOEt", "EtOH", ""),
                           label + " → sodium ethoxide in ethanol")
            if above in {"MeSO2Cl", "MsCl"} and below == "N":
                label = read(0, y.start-28, x.start, y.stop+28)
                smi = _alkyl_label(label)
                if smi.endswith("O"):
                    yield preview, molecule, smi, ("MsCl/base", "", ""), label + " → " + above + "; verify base"
            if (read(x.start, top, x.stop, y.start-20) != "1)BH3,THF"
                    or read(x.start, y.start-20, x.stop, y.start) != "2)H2O2,-OH" or below):
                continue
            yield preview, molecule, "", ("BH3", "THF", ""), "Box 1: BH3 in THF, then alkaline peroxide"
            for yy, xx in arrows:
                if not (0 <= xx.start-right <= 22 and abs(yy.start-y.start) <= 10):
                    continue
                if read(xx.start, top, xx.stop, bottom) != "PCC":
                    continue
                for a, b, c, d in boxes:
                    if 0 <= a-xx.stop <= 22 and b < yy.start < d:
                        yield (image.crop((0, min(b, top), c, max(d, bottom))), molecule, "",
                               ("BH3 then PCC", "THF", ""), "Box 2: hydroboration/oxidation, then PCC")
    yield from _condensed_rows(image, ink, spans, arrows)
    yield from _joined_rows(image, ink, spans, boxes, arrows)


def _base(image):
    """Confirm the six-membered aromatic base independently of the PDF's N label."""
    ink = np.asarray(image.convert("L")) < 150
    for y, x in _arrows(ink):
        if x.stop < image.width/2:
            continue
        base = image.crop((x.start, y.stop, x.stop, min(image.height, y.stop+80)))
        return set(_printed_readings(base)) == {"c1ccncc1"}
    return False
