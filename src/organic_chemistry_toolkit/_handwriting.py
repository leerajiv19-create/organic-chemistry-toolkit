"""Combine independent local readers for review, without choosing a winner."""

from pathlib import Path

import numpy as np
from PIL import ImageDraw, ImageFont
from rdkit import Chem
from scipy import ndimage

from . import _drawing_reader as reader
from . import _hand_labels as labels
from ._spectrum_image import _check_size, _rgb


def _groups(image):
    """Find small groups of detached letters next to a large connected drawing."""
    marks, count = ndimage.label(np.asarray(image.convert("L")) < 175, np.ones((3, 3)))
    if not 3 <= count <= 48:
        return
    boxes = {(x.start, y.start, x.stop, y.stop): index
             for index, (y, x) in enumerate(ndimage.find_objects(marks), 1)
             if y.stop - y.start >= 3}
    if not boxes:
        return
    main = max(boxes, key=lambda b: max(b[2]-b[0], b[3]-b[1]))
    scale = max(main[2]-main[0], main[3]-main[1])
    small = sorted(b for b in boxes if max(b[2]-b[0], b[3]-b[1]) < .55 * scale)
    while small:
        x, y, r, b = small.pop(0)
        group = 1
        for box in small.copy():
            left, top, right, bottom = box
            h = max(bottom-top, b-y)
            if left-r <= .55*h and min(b, bottom) - max(y, top) > .1*h:
                small.remove(box)
                y, r, b = min(y, top), max(r, right), max(b, bottom)
                group += 1
        if (not 2 <= group <= 5 or b-y < 12 or not .55 < (r-x)/(b-y) < 3.5
                or (marks[max(0, y-1):b+1, max(0, x-1):r+1] == boxes[main]).any()):
            continue
        yield x, y, r, b


def _reletter(image):
    """Reprint a detached, recognized terminal label on a temporary copy."""
    from matplotlib import get_data_path
    image = _rgb(image)
    image.thumbnail((1100, 800))
    result = image.copy()
    pen = ImageDraw.Draw(result)
    found = []
    for x, y, r, b in _groups(image):
        raw, _ = labels._read(image.crop((x, y, r, b)))
        matches = {labels._normalize(t) for t in raw} & {"Br", "Cl", "OH", "NH2", "CH3", "CN", "COOH"}
        if len(matches) != 1:
            continue
        token, = matches
        # Keep the reprinted group inside its own bounding rectangle.
        height = max(8, round((b-y)*.7))
        font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), height)
        if pen.textlength(token, font=font) > r-x+2:
            continue
        pen.rectangle((x-1, y-1, r, b), fill="white")
        pen.text((x, (y+b)//2), token, fill="black", font=font, anchor="lm")
        found.append(token)
        if len(found) == 3:
            break
    return result, found


def _proposals(image):
    from ._hand_bonds import _suggest, _labeled_ring
    _check_size(*image.size)
    options, notes = {}, []

    def add(name, value):
        if value and value not in options:
            options[value] = name

    for i, value in enumerate(_suggest(image), 1):
        add(f"geometry {i}", value)
    if labels._path().is_file():
        def recognize(crop):
            return [labels._normalize(t) for t in labels._read(crop)[0]]

        try:
            rings = _labeled_ring(image, recognize)
            for i, value in enumerate(rings, 1):
                add(f"ring {i}", value)
            if len(rings) > 1:
                notes.append("Uncertain ring size: count the vertices before choosing.")
        except (ValueError, RuntimeError, OSError) as exc:
            notes.append(str(exc))
    if reader._jar().is_file():
        try:
            readings = reader._review_readings(image, True)
            for name, value in zip(("ink", "gray", "thin"), readings):
                add(name, value)
            if labels._path().is_file():
                printed, tokens = _reletter(image)
                if tokens:
                    notes.append("Check detected lettering: " + ", ".join(tokens) + ".")
                    replacements = reader._readings(printed, True)
                    for i, value in enumerate(replacements, 1):
                        if value and _consistent(value, tokens):
                            add(f"lettering {i}", value)
                    if any(_consistent(s, tokens) for s in options):
                        options = {s: source for s, source in options.items() if _consistent(s, tokens)}
            else:
                notes.append("Download the label model to check attached lettering.")
        except (ValueError, RuntimeError, OSError) as exc:
            notes.append(str(exc))
    else:
        notes.append("Download MolVec to add bond and lettering readings.")
    return [(name, value) for value, name in options.items()], notes


def _consistent(smiles, tokens):
    """Prefer previews that actually contain the detected terminal group."""
    patterns = {"Br": "[Br;D1]", "Cl": "[Cl;D1]", "OH": "[OH]", "NH2": "[NH2]",
                "CN": "C#N", "COOH": "C(=O)[OH]", "CH3": "[CH3]"}
    mol = Chem.MolFromSmiles(smiles)
    return all(len(mol.GetSubstructMatches(Chem.MolFromSmarts(patterns[t]))) >= tokens.count(t)
               for t in set(tokens))
