"""Review single-substrate product questions on a clean, upright page."""

import re

import numpy as np
from PIL import Image
from rdkit import Chem
from scipy import ndimage

from . import _drawing_reader as reader, _hand_labels as labels
from ._spectrum_image import _check_size, _rgb


def _major_prompt(text, *, single=False):
    """Only use an explicit page-wide request; ignore mixed question pages."""
    words = " ".join(text.lower().split())
    if (len(re.findall(r"\b\d+[.)]?\s*\(\d+\s*(?:pts?|points?)\b", words)) > 1
            or re.search(r"\b(?:do not|don't|never)\s+(?:give|draw|predict|show)\b", words)
            or re.search(r"\b(?:all|minor) products?\b", words)):
        return False
    if not single and re.search(r"\bdraw the structures?(?:\(s\))? of the major products?(?:\(s\))? "
                                r"of each reaction\b", words[:600]):
        return True
    if single:
        return bool(re.search(
            r"\b(?:give|draw|predict|show) the (?:structure of the )?(?:single )?major product"
            r"(?: \((?:compound )?\d+\)| \(or two major products,? if (?:you think )?two are(?: formed)?\))?"
            r" (?:obtained )?(?:(?:in|for|of) (?:the following|this|the) reaction\b|for step [a-z]\))",
            words[:600]))
    return bool(re.search(
        r"\b(?:give|draw|predict|show) the (?:skeletal structure \(molecular graph\) for the )?"
        r"single major product(?: \(or two major products,? if (?:you think )?two are(?: formed)?\))? "
        r"(?:for|of) each of the following reactions\b", words[:600]
    ))


def _bands(mask, gap):
    merged = ndimage.maximum_filter1d(mask, size=gap)
    return [s for s, in ndimage.find_objects(ndimage.label(merged)[0])]


def _tight(image, ink, x, y, pad):
    v, u = np.where(ink[y, x])
    if not len(u):
        return None
    left, top = max(x.start, x.start + u.min() - pad), max(y.start, y.start + v.min() - pad)
    crop = image.crop((left, top, min(x.stop, x.start + u.max() + pad + 1),
                       min(y.stop, y.start + v.max() + pad + 1)))
    crop.info["row_origin"] = (left, top)
    return crop


def _answer_footer(image, ink, band, ys, xs):
    """Recognize a formula hint just above a long horizontal answer rule."""
    right = slice(xs.stop, image.width)
    spans = _bands(ink[band, right].any(axis=1), 1)
    if len(spans) != 2:
        return None
    hint, rule = spans
    h = ys.stop - ys.start
    if (band.start + hint.start < ys.stop + 2*h or hint.stop - hint.start > 3*h
            or rule.stop - rule.start > h/2 or rule.start - hint.stop > h):
        return None
    line = ink[band][rule].any(axis=0)
    if (line.sum() < .6*image.width or len(_bands(line, 1)) != 1
            or not line[xs].all()):
        return None
    end = band.start + rule.start
    crop = _tight(image, ink, right, slice(ys.stop, end), max(2, h//3))
    try:
        readings = _texts(crop)
    except (ValueError, RuntimeError, OSError):
        return None
    if len(readings) == 1 and re.fullmatch(r"C\d+H\d+(?:(?:Br|Cl|[FNOSIP])\d*)*", readings[0]):
        return slice(band.start, end), readings[0]


def _product_hint(image, ink, ys, xs, limit):
    """Read an explicit product formula below the arrow, never the next row."""
    h = ys.stop - ys.start
    right = slice(xs.stop, image.width)
    start = ys.stop
    end = min(limit, start + 12*h)
    spans = _bands(ink[start:end, right].any(axis=1), 3)
    if len(spans) != 2 or spans[1].start - spans[0].stop > h:
        return None
    if any(not h/2 <= s.stop-s.start <= 3*h for s in spans):
        return None
    lines = [_tight(image, ink, right, slice(max(start, start+s.start-4),
              min(end, start+s.stop+4)), 4) for s in spans]
    try:
        header = {labels._normalize(t).lower() for t in labels._read(lines[0], max_aspect=32)[0]}
        if not header.intersection({"hint:themolecularformulaofthis", "themolecularformulaofthis"}):
            return None
        values = _texts(lines[1])
    except (ValueError, RuntimeError, OSError):
        return None
    if len(values) == 1:
        match = re.fullmatch(r"productis(C\d*H\d*(?:(?:Br|Cl|[FNOSIP])\d*)*)[.]?", values[0])
        if match:
            return start + spans[1].stop, match[1]


def _number(image, ink, x, y, h):
    """Only excuse a small, isolated compound number, never an arbitrary mark."""
    v, u = np.where(ink[y, x])
    if not len(v) or not (.65*h <= np.ptp(v) <= 2*h and .35*h <= np.ptp(u) <= 2*h):
        return False
    try:
        text = _texts(_tight(image, ink, x, y, h//3))
    except (ValueError, RuntimeError, OSError):
        return False
    return len(text) == 1 and bool(re.fullmatch(r"\d{1,2}", text[0]))


def _numbered_blank(image, ink, ys, xs):
    """Check the entire answer area before stripping paired numbers or an empty frame."""
    h = ys.stop - ys.start
    band = next(b for b in _bands(ink.any(1), h) if b.start <= ys.start < b.stop)
    right = slice(xs.stop, image.width)
    v, u = np.where(ink[band, right])
    if len(v):
        # A closed rectangle with four solid edges. No product ink is
        # permitted inside it, except a compound number near the bottom.
        frame = ink[band, right][v.min():v.max()+1, u.min():u.max()+1]
        height, width = frame.shape
        if min(height, width) < 6*h or not v.min() < ys.start-band.start < v.max():
            return None
        for side in (frame, frame.T):
            solid = side.all(1)
            if not solid[:h].any() or not solid[-h:].any():
                return None
        margin = max(1, h//2)
        inside = frame[margin:-margin, margin:-margin]
        if inside[:int(.8*len(inside))].any():
            return None
        if inside.any():
            x = slice(xs.stop+u.min()+margin, xs.stop+u.max()+1-margin)
            y = slice(band.start+v.min()+margin, band.start+v.max()+1-margin)
            if not _number(image, ink, x, y, h):
                return None
    else:
        # A separate baseline beneath both sides of the arrow.
        tail = slice(band.stop, min(image.height, band.stop+4*h))
        if not _number(image, ink, right, tail, h) or not _number(image, ink, slice(0, xs.start), tail, h):
            return None
        if ink[tail, xs].any():
            return None
        return band
    left = slice(0, xs.start)
    last = _bands(ink[band, left].any(1), 2)[-1:]
    if last and band.start+last[0].start > ys.stop+2*h:
        tail = slice(band.start+last[0].start-1, band.stop)
        if _number(image, ink, left, tail, h) and not ink[tail, xs].any():
            band = slice(band.start, tail.start)
    return band


def _compact_row(image, ink, band, arrows):
    """Read an inline addition or two consecutive, labelled shafts with one blank."""
    (ys, xs), *later = arrows
    h = ys.stop - ys.start
    if len(later) > 1 or band.stop-band.start > 20*h:
        return None
    end = arrows[-1][1].stop
    if ink[band, end:].any() or ink[ys.stop:band.stop, xs].any():
        return None
    upper = _tight(image, ink, xs, slice(band.start, ys.start), max(2, h//3))
    boundary = xs.start
    if later:
        y, x = later[0]
        if (abs(y.start-ys.start) > h//2 or not 0 < x.start-xs.stop < 4*h
                or ink[band, xs.stop:x.start].any() or ink[y.stop:band.stop, x].any()):
            return None
        top = upper
        bottom = _tight(image, ink, x, slice(band.start, y.start), max(2, h//3))
        if not top or not bottom or _condition_choices(_texts(top), _texts(bottom)) != {("O3/H2O2", "", "")}:
            return None
    else:
        # Keep the plus signs as evidence: a detached atom label alone
        # must never be taken out of a substrate and treated as reagent.
        spans = _bands(ink[band, :boundary].any(0), h)
        if len(spans) < 2 or boundary-spans[-1].stop > 5*h:
            return None
        bottom = upper
        for a, b in zip(spans, spans[1:]):
            cut = (a.stop+b.start)//2
            v = np.flatnonzero(ink[band, cut:boundary].any(1)) + band.start
            if (boundary-cut > 22*h or v[-1]-v[0] > 3*h
                    or v[0] >= ys.stop or v[-1] < ys.start):
                continue
            top = _tight(image, ink, slice(cut, boundary), band, max(3, h//3))
            readings = _texts(top)
            if any(s.startswith("+") for s in readings):
                if (not all(s.startswith("+") for s in readings)
                        or len(_condition_choices(readings, _texts(bottom), bottom)) != 1):
                    return None
                boundary = cut
                break
        else:
            return None
    left = slice(0, boundary)
    lines = _bands(ink[band, left].any(1), 1)
    if not lines:
        return None
    first = lines[0]
    if len(lines) > 1 and h <= first.stop-first.start <= 3*h and band.start+first.stop < ys.start:
        label = _tight(image, ink, left, slice(band.start, band.start+first.stop+1), 3)
        text = _texts(label)
        if len(text) == 1 and re.fullmatch(r"[A-Za-z]\)", text[0]):
            band = slice(band.start+first.stop, band.stop)
    substrate = _tight(image, ink, left, band, 2*h)
    if substrate and min(substrate.size) >= 2*h:
        # Preserve fine dashes on small drawings before the two print passes.
        if max(substrate.size) <= 120:
            substrate = substrate.resize(tuple(round(1.5*n) for n in substrate.size), Image.Resampling.LANCZOS)
        return substrate, top, bottom


def _columns(ink):
    """Require a shared empty gutter and repeated pairs of independent labelled arrows."""
    mid = ink.shape[1]//2
    left = list(reader._arrows(ink[:, :mid]))
    right = list(reader._arrows(ink[:, mid:]))
    if not 2 <= len(left) == len(right) <= 10:
        return None
    clear = np.ones(ink.shape[1], dtype=bool)
    for (y, x), (v, other) in zip(left, right):
        u = slice(mid+other.start, mid+other.stop)
        width = x.stop-x.start
        if (u.start-x.stop <= width or abs(v.start-y.start) >= .16*width
                or not .6*width < u.stop-u.start < 1.6*width):
            return None
        block = ink[max(0, min(v.start, y.start)-width//2):max(v.stop, y.stop)+width//2]
        clear &= ~block.any(axis=0)
        # A second shaft following an intermediate or a reagent box
        # alone isn't evidence of another column.
        if not block[:, mid:u.start].any() or block[:, u.stop:].any():
            return None
    gutters = [s for s in _bands(clear, 1) if s.start <= mid < s.stop]
    return len(left) if gutters and gutters[0].stop-gutters[0].start >= .06*ink.shape[1] else None


def _rows(image, *, with_hints=False, _split=True):
    """Yield row preview, substrate, above-arrow and below-arrow images."""
    _check_size(*image.size)
    image = _rgb(image)
    image.thumbnail((1800, 2400))
    ink = np.asarray(image.convert("L")) < 155
    arrows = list(reader._arrows(ink))
    if len(arrows) > 20:
        raise ValueError("Crop to one column of at most 20 reaction rows.")
    if _split and len(arrows) >= 2 and (height := _columns(ink)):
        mid = image.width//2
        columns = [list(_rows(image.crop((a, 0, b, image.height)), with_hints=with_hints, _split=False))
                   for a, b in ((0, mid), (mid, image.width))]
        if all(len(col) == height for col in columns):
            for col in columns:
                for row in col:
                    row[1].info.pop("row_origin", None)  # column-local, not full-page coordinates
                yield from col
            return
    for index, (ys, xs) in enumerate(arrows):
        h = ys.stop - ys.start
        width = xs.stop - xs.start
        bands = _bands(ink.any(axis=1), max(3, round(width * .10)))
        band = next(b for b in bands if b.start <= ys.start < b.stop)
        aligned = sorted(((y, x) for y, x in arrows if band.start <= y.start < band.stop),
                         key=lambda arrow: arrow[1].start)
        if aligned[0] == (ys, xs):
            try:
                compact = _compact_row(image, ink, band, aligned)
            except (ValueError, RuntimeError, OSError):
                compact = None
            if compact:
                row = (image.crop((0, band.start, aligned[-1][1].stop, band.stop)), *compact)
                yield (*row, "") if with_hints else row
                continue
        footer = _answer_footer(image, ink, band, ys, xs)
        formula = ""
        if footer:
            band, formula = footer
        # A long workup line can overhang the arrowhead. Keep it intact,
        # but reject products aligned with the shaft or separated by a gap.
        end = xs.stop
        if not footer and ink[band, end:].any():
            extension = np.flatnonzero(ink[band, end:].any(axis=0))
            if (extension[-1] > .2*width or extension[0] > h
                    or ink[ys, end:].any() or not ink[band, end-h:end].any()):
                band = _numbered_blank(image, ink, ys, xs)
                if not band:
                    continue
            else:
                end = min(image.width, end + int(extension[-1]) + h)
        if band.stop-band.start > 1.25*width or len(aligned) != 1:
            continue
        # A short catalyst label may straddle the tail of the arrow.
        boundary = xs.start
        if ink[band, xs.start-1].any():
            gaps = _bands(ink[band, :xs.start].any(0), h)
            if len(gaps) >= 2 and gaps[-1].start > xs.start - .2*width:
                boundary = (gaps[-2].stop + gaps[-1].start)//2
        # Separate an optional small question letter from a larger substrate.
        left = ink[band, :boundary]
        spans = _bands(left.any(axis=0), max(3, h))
        start = 0
        if len(spans) == 2 and spans[0].stop-spans[0].start < .22*width:
            a, b = spans
            if (np.count_nonzero(left[:, a].any(axis=1)) < 3*h
                    and b.stop-b.start > 2*(a.stop-a.start)):
                start = (a.stop+b.start)//2
        substrate = _tight(image, ink, slice(start, boundary), band, h*2)
        if substrate is None or min(substrate.size) < 2*h:
            continue
        area = slice(boundary, end)
        top = _tight(image, ink, area, slice(band.start, ys.start), max(2, h//3))
        bottom = _tight(image, ink, area, slice(ys.stop, band.stop), max(2, h//3))
        if top or bottom:
            preview_end = image.width if footer else end
            preview_bottom = band.stop
            if with_hints and not footer:
                limit = image.height if index+1 == len(arrows) else (ys.stop + arrows[index+1][0].start)//2
                clue = _product_hint(image, ink, ys, xs, limit)
                if clue:
                    y, formula = clue
                    preview_bottom = max(preview_bottom, y)
                    preview_end = image.width
            row = (image.crop((0, band.start, preview_end, preview_bottom)), substrate, top, bottom)
            yield (*row, formula) if with_hints else row


def _condition(top, bottom):
    """Map complete, recognized lines only. Keep solvent and workup distinct."""
    if not top:
        return None
    line = re.sub(r"^(?:a|1)[.)]", "", top)
    workup = re.sub(r"^(?:b|2)[.)]", "", bottom)
    if top in {"+Cl2", "+Br2", "+Cl2+H2O", "+Br2+H2O"} and not bottom:
        return top.split("+")[1], "water" if top.endswith("+H2O") else "", ""
    if top in {"+H2O", "H2O"} and bottom in {"1MHNO3", "H+", "H3O+"}:
        return "H2O/H+", "water", ""
    if top == "H3O+" and bottom in {"", "H2O"}:
        return "H2O/H+", "water", ""
    if top == "CH3CH2ONa" and bottom == "CH3CH2OH":
        return "NaOEt", "EtOH", ""
    if line in {"O3", "O3,CH2Cl2"}:
        medium = "CH2Cl2" if "," in line else ""
        if workup in {"H2O2", "H2O,H2O2", "H2O(+H2O2)"}:
            return "O3/H2O2", medium, ""
        if workup in {"(CH3)2S", "Me2S", "DMS"}:
            return "O3/Me2S", medium, ""
    if line == "BD3,THF" and workup in {"H2O2,OH", "H2O2,-OH", "H2O2,OH-", "H2O2,NaOH"}:
        return "BD3", "THF", ""
    if line in {"Hg(OAc)2,H2O,THF", "Hg(OAc)2,H2O"} and workup in {
            "NaBH4,OH", "NaBH4,-OH", "NaBH4,OH-", "NaBH4,NaOH"}:
        return "Hg(OAc)2 then NaBH4", "THF" if line.endswith(",THF") else "", ""
    if (top in {"1)MildH3O+", "1)H3O+"} and bottom == "2)TsOH,Benzenesolvent,-H2O"):
        return "H3O+ then TsOH", "benzene", ""
    if top == "HCl(cold)" and bottom == "(irreversibleconditions)":
        return "HCl (kinetic)", "", ""
    if top == "HCl(cold)" and not bottom:
        return "HCl (cold)", "", ""
    if top == "H2O" and bottom in {"catH2SO4", "cat.H2SO4", "H2SO4(cat)", "H2SO4(cat.)"}:
        return "H2O/H+", "water", ""
    if ((top, bottom) in {("ICH2ZnI", "ether"), ("ICH2ZnI,ether", "")}
            or re.fullmatch(r"CH2I2,Zn[-–]Cu", top) and bottom == "ether"):
        return "ICH2ZnI/ether", "ether", ""
    if (top, bottom) in {("a)Mg,ether", "b)H2O"), ("1)Mg,ether", "2)H2O"),
                         ("1.Mg,ether", "2.H2O")}:
        return "Mg then water", "ether", ""
    if top in {"Me2NH", "(CH3)2NH", "HN(CH3)2", "dimethylamine"} and not bottom:
        return "dimethylamine", "", ""
    if top in {"HCl", "HBr", "Br2", "Cl2"} and bottom in {"CH2Cl2", "CHCl3", "MeOH", "CH3OH"}:
        return top, "MeOH" if bottom == "CH3OH" else bottom, ""
    salt, comma, medium = re.sub(r"^1equ(?:iv)?\.?", "", top).partition(",")
    if bool(comma) != bool(bottom) and (medium or bottom) in {"CH3OH", "MeOH"}:
        if salt in {"NaOMe", "CH3ONa", "NaOCH3", "MeONa"}:
            return "NaOMe", "MeOH", ""
    if bool(comma) != bool(bottom) and (medium or bottom) in {"DMSO", "DMF", "EtOH", "MeOH", "acetone"}:
        if salt in {"NaOEt", "NaOMe", "NaN3", "NaCN", "NaSH", "NaOAc"}:
            return salt, medium or bottom, ""
        if salt == "N=N=NNa":
            return "NaN3", medium or bottom, ""
    if not bottom:
        if top == "HCl,catFeCl3":
            return "HCl/FeCl3", "", ""
        if top in {"catHg(OAc)2,H2O", "Hg(OAc)2,H2O"}:
            return "Hg(OAc)2/H2O", "water", ""
        if top in {"CH3I,K2CO3", "MeI,K2CO3"}:
            return "CH3I/K2CO3", "", ""
        if top == "P2O5":
            return "P2O5", "", ""
    if line in {"BH3·THF", "BH3•THF", "BH3.THF", "BH3,THF", "BH3"} and workup in {
            "H2O2,NaOH", "H2O2,OH-", "H2O2,-OH", "NaOH,H2O2", "H2O2,OH"}:
        return "BH3", "THF" if "THF" in line else "", ""
    if line in {"H2,Pd/C", "H2/Pd-C"} and bottom in {"", "Roomtemperature", "rt"}:
        return "H2/Pd-C", "", ""
    if top in {"H2,Pt/C", "H2/Pt-C"} and bottom in {"", "Roomtemperature", "rt"}:
        return "H2/Pt-C", "", ""
    if workup in {"H3O+", "H3O+wkup", "H3O+workup", "H2O"}:
        hydride, _, solvent = line.partition(",")
        if hydride in {"LiAlH4", "NaBH4"} and solvent in {"", "ether", "THF"}:
            return hydride, solvent, ""
    acid = {"TsOH(cat)", "TsOH,(cat)", "TsOH(cat.)", "TsOH,(cat.)"}
    if top in acid and not bottom:
        return "TsOH (cat)", "", ""
    if bottom in acid and top in {"H3C-NH2", "CH3NH2", "MeNH2"}:
        return "primary amine/H+", "", "CN"
    if bottom in acid and top in {"Me2NH", "(CH3)2NH"}:
        return "secondary amine/H+", "", "CNC"
    if not bottom:
        if top in {"Methanol,roomtemperature", "Ethanol,roomtemperature"}:
            return ("MeOH" if top.startswith("Methanol") else "EtOH"), "", ""
        pair = top.replace(",", "/")
        if pair in {"Br2/FeBr3", "Cl2/FeCl3", "HNO3/H2SO4", "HBr/ROOR", "NaBH4/CeCl3",
                    "Na/NH3", "CH3Cl/AlCl3", "CH3COCl/AlCl3", "O3/Me2S", "O3/H2O2"}:
            return pair, "", ""
        reagent, _, medium = top.partition(",")
        solvents = {"": "", "CHCl3": "CHCl3", "CH2Cl2": "CH2Cl2", "H2O": "water",
                    "H2O(excess)": "water", "MeOH": "MeOH", "CH3OH": "MeOH"}
        if reagent in {"HCl", "HBr", "Br2", "Cl2", "NaOH", "NaBH4", "mCPBA", "PCC"} and medium in solvents:
            return reagent, solvents[medium], ""
    return None


def _texts(image):
    if image is None:
        return [""]
    return list(dict.fromkeys(labels._normalize(t).replace("⁺", "+")
                              for t in labels._read(image, max_aspect=16)[0]))


def _parts(image, horizontal):
    ink = np.asarray(image.convert("L")) < 155
    if horizontal:
        return [image.crop((0, band.start, image.width, band.stop)) for band in _bands(ink.any(1), 3)]
    return [image.crop((band.start, 0, band.stop, image.height)) for band in _bands(ink.any(0), 7)]


def _partner(image, pattern):
    # Compare independent chemical constraints with the molecular previews.
    query = Chem.MolFromSmarts(pattern)
    readings = reader._review_readings(image, True)
    possible = {s for s in readings if s and Chem.MolFromSmiles(s).HasSubstructMatch(query)}
    return next(iter(possible)) if len(possible) == 1 else ""


def _ordered(top, bottom):
    """Require all four operations in order, including an actual drawn carbonyl."""
    if top is None or bottom is None:
        return None
    first, last = _parts(top, True), _parts(bottom, True)
    if len(first) != 2 or len(last) != 2:
        return None
    if (_texts(first[0]) != ["1)PBr3"] or _texts(first[1]) != ["2)a)Mg,ether"]
            or _texts(last[1]) != ["c)mildH3O+workup"]):
        return None
    pieces = _parts(last[0], False)
    if len(pieces) != 2 or _texts(last[0]) != ["b)"]:
        return None
    partner = _partner(pieces[1], "[#6][CX3]=O")
    if partner:
        return ("1) PBr3 · 2a) Mg, ether · b) check carbonyl: " + partner + " · c) mild H3O+ workup",
                ("PBr3 then Mg then carbonyl", "ether", partner))


def _matching_tert_butyl(anion, alcohol):
    """Compare the isolated four-arm bond components, excluding O(-) and OH."""
    masks = []
    for image in (anion, alcohol):
        ink = np.asarray(image.convert("L")) < 155
        ids, count = ndimage.label(ink, np.ones((3, 3)))
        if count != (4 if image is anion else 3):
            return False
        bounds = ndimage.find_objects(ids)
        y, x = bounds[-1]
        if x.stop-x.start < .55*image.width or y.stop-y.start < .4*image.height:
            return False
        masks.append(ids[y, x] == count)
    a, b = masks
    if max(abs(i-j) for i, j in zip(a.shape, b.shape)) > 2:
        return False
    resized = ndimage.zoom(b, np.divide(a.shape, b.shape), order=0)
    return (np.logical_and(a, resized).sum() > .6*np.logical_or(a, resized).sum())


def _drawn_alkoxide(top, bottom, upper):
    """MolVec may omit an isolated counterion. Check it separately by OCR."""
    sodium = any("Na" in text for text in upper)
    potassium = any("K" in text for text in upper)
    if bottom is None or sodium == potassium:
        return None
    pieces = _parts(top, False)
    if len(pieces) != 2:
        return None
    ion = _texts(pieces[1])
    if potassium:
        if ({"K", "K+", "K⊕"}.intersection(ion) and all(re.fullmatch(r"K[^A-Za-z0-9−-]?", t) for t in ion)
                and _texts(bottom) == ["XOH"] and _matching_tert_butyl(pieces[0], bottom)
                and set(reader._readings(pieces[0], True)) - {""} == {"CC(C)(C)[O-]"}):
            return "KOtBu", "tBuOH", ""
        return None
    if not {"Na", "Na+"}.intersection(ion) or any(not re.fullmatch(r"Na[^A-Za-z0-9−-]?", text) for text in ion):
        return None
    if (reader._review_readings(top, True) == ["CC(C)(C)[O-]"] * 2
            and reader._review_readings(bottom, True) == ["CC(C)(C)O"] * 2):
        return "NaOtBu", "tBuOH", ""


def _drawn_dimethylamine(top):
    """Two left methyl labels joined by diagonal bonds to a central N-H."""
    w, h = top.size
    if not 1 < w/h < 1.5:
        return False
    left, right = round(.44*w), round(.47*w)
    for y in (0, 2*h//3):
        if _texts(top.crop((0, y, left, y+h//3))) != ["H3C"]:
            return False
    if _texts(top.crop((right, h//3, w, 2*h//3))) != ["N-H"]:
        return False
    ink = np.asarray(top.convert("L")) < 155
    for half in (ink, ink[::-1]):
        link = half[h//4:2*h//5, round(.39*w):round(.53*w)]
        y, x = np.where(link)
        if len(x) < h//10 or np.ptp(y) < .06*h or np.ptp(x) < .03*w or np.cov(x, y)[0, 1] <= 0:
            return False
    return True


def _drawn_peroxide(bottom):
    """Require a catalyst prefix and an uncontradicted dialkyl peroxide graph."""
    pieces = _parts(bottom, False)
    if len(pieces) != 2 or "cat." not in _texts(pieces[0]):
        return False
    graphs = set(reader._review_readings(pieces[1], True)) - {""}
    return graphs == {"CC(C)(C)OOC(C)(C)C"}


def _condition_choices(upper, lower, bottom=True):
    return {_condition(a, b) for a in upper for b in lower if b or bottom is None} - {None}


def _conditions(top, bottom):
    if top is not None and bottom is None:
        stages = _parts(top, True)
        if len(stages) == 2:
            first, second = map(_texts, stages)
            profiles = _condition_choices(first, second)
            if len(profiles) == 1:
                profile = profiles.pop()
                if (profile[0] in {"BD3", "Hg(OAc)2 then NaBH4", "O3/H2O2"}
                        or profile[0] == "Mg then water" and len(first) == len(second) == 1):
                    return " / ".join(first) + " · " + " / ".join(second), profile
    sequence = _ordered(top, bottom)
    if sequence:
        return sequence

    upper, lower = _texts(top), _texts(bottom)
    choices = _condition_choices(upper, lower, bottom)
    evidence = [" / ".join(lines) or "?" for lines in (upper, lower) if lines != [""]]
    if upper == ["HBr"] and bottom is not None and not choices and _drawn_peroxide(bottom):
        evidence.append("verify drawn di-tert-butyl peroxide")
        choices.add(("HBr/ROOR", "", ""))
    if (bottom is None and any("N-H" in t for t in upper) and _drawn_dimethylamine(top)):
        evidence.append("verify two methyl branches on N-H")
        choices.add(("dimethylamine", "", ""))
    if not choices and (alkoxide := _drawn_alkoxide(top, bottom, upper)):
        evidence.append("verify drawn " + alkoxide[0] + " in tert-butanol")
        choices.add(alkoxide)
    if upper == ["NH2"] and bottom is None:
        partner = _partner(top, "[CX4][NH2]")
        if partner:
            evidence.append("verify drawn alkylamine: " + partner)
            choices.add(("alkylamine/SNAr", "", partner))
    if "H2SO4" in upper and "(largeexcess)" in lower:
        parts = _parts(bottom, False)
        if len(parts) >= 2 and _partner(parts[0], "c1ccccc1") == "c1ccccc1":
            evidence.append("verify benzene in excess")
            choices.add(("H2SO4/benzene", "", "c1ccccc1"))
    # Line-angle glycol can look like HOOH to a text reader. Require two
    # agreeing molecular readings before proposing the glycol profile.
    acid = any(_condition(b, "") == ("TsOH (cat)", "", "") for b in lower)
    if ("HOOH" in upper and acid
            and reader._review_readings(top, True) == ["OCCO", "OCCO"]):
        choices.add(("ethylene glycol/H+", "", ""))
        evidence.append("bond reading: OCCO")
    if acid and any(a in {"H3C-N-H", "H3C-N-H,-H2O"} for a in upper):
        # A vertically drawn methyl branch can disappear in line OCR.
        # Require both the upper label and a narrow descending bond.
        half = top.crop((0, 0, top.width, top.height//2))
        ink = np.asarray(half.convert("L")) < 155
        stem = ink[-max(3, half.height//5):]
        if (stem.any(axis=0).sum() <= .08*top.width and stem.all(axis=0).any()
                and "CH3" in _texts(half)):
            choices.add(("secondary amine/H+", "", "CNC"))
            evidence.append("upper branch: CH3")
    return " · ".join(evidence), next(iter(choices)) if len(choices) == 1 else None
