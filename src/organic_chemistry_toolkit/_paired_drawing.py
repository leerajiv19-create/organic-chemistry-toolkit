"""Review-only reading of separated, printed furan + dicyanoalkene drawings."""

import re

import numpy as np
from PIL import ImageOps
from rdkit import Chem
from scipy import ndimage

from . import _drawing_reader as reader


def _separator(ink):
    """Find one isolated cross with blank gutters, not a bond or a dash."""
    from ._reaction_rows import _bands

    spans = _bands(ink.any(axis=0), 1)
    crosses = []
    for left, span, right in zip(spans, spans[1:], spans[2:]):
        w = span.stop - span.start
        if w < 6 or min(span.start-left.stop, right.start-span.stop) < w:
            continue
        column = ink[:, span]
        rows = np.flatnonzero(column.any(axis=1))
        cross = column[rows[0]:rows[-1]+1]
        h = len(cross)
        if not .8*w <= h <= 1.25*w or h > len(ink)/3:
            continue
        y, x = np.indices(cross.shape)
        if (cross.sum(axis=0).max() >= .9*h and cross.sum(axis=1).max() >= .9*w
                and not cross[(abs(x-(w-1)/2) > .16*w) & (abs(y-(h-1)/2) > .16*h)].any()):
            crosses.append(span)
    return crosses[0] if len(crosses) == 1 else None


def _label(image, x, y):
    from ._reaction_rows import _texts

    crop = image.crop((x.start, y.start, x.stop, y.stop))
    return _texts(ImageOps.expand(crop, 4, "white"))


def _cyano_labels(image, size):
    """Require a single bond skeleton and two separate two-letter nitrile labels."""
    ink = np.asarray(image.convert("L")) < 155
    components = ndimage.find_objects(ndimage.label(ink, np.ones((3, 3)))[0])
    skeletons = [(y, x) for y, x in components if x.stop-x.start > 3*size]
    if len(skeletons) != 1 or len(components) != 5:
        return False
    skeleton, = skeletons
    components.remove(skeleton)
    components.sort(key=lambda part: (part[0].start, part[1].start))
    for a, b in zip(components[::2], components[1::2]):
        (y1, x1), (y2, x2) = sorted((a, b), key=lambda part: part[1].start)
        if (max(abs(y1.start-y2.start), abs(y1.stop-y2.stop)) > size/4
                or not 0 <= x2.start-x1.stop <= size/3):
            return False
        y = slice(min(y1.start, y2.start), max(y1.stop, y2.stop))
        x = slice(x1.start, x2.stop)
        if _label(image, x, y) not in (["CN"], ["NC"]):
            return False
    return True


def _paired_preview(image, top, bottom):
    """Return two agreed SMILES for manual review, or abstain on ambiguity."""
    from ._reaction_rows import _bands, _texts

    if image is None or top is None or bottom is None:
        return ()
    ink = np.asarray(image.convert("L")) < 155
    plus = _separator(ink)
    if plus is None or ink[[0, -1]].any() or ink[:, [0, -1]].any():
        return ()
    size = plus.stop-plus.start
    spans = _bands(ink[:, :plus.start].any(axis=0), size)
    if len(spans) not in (1, 2):
        return ()
    start = 0
    try:
        if (_texts(top) != ["mildheating"]
                or _texts(bottom) != ["(irreversibleconditions)"]):
            return ()
        if len(spans) == 2:
            letter, drawing = spans
            start = (letter.stop+drawing.start)//2
            y, x = ndimage.find_objects(ink[:, :start].astype(int))[0]
            if x.stop-x.start > 2*size or y.stop-y.start > 2*size:
                return ()
            text = _label(image, x, y)
            if len(text) != 1 or not re.fullmatch(r"[a-z]\)", text[0]):
                return ()
        left = image.crop((start, 0, plus.start, image.height))
        right = image.crop((plus.stop, 0, image.width, image.height))
        if not _cyano_labels(right, size):
            return ()
        pair = []
        for crop in (left, right):
            readings = reader._printed_readings(crop)
            if len(readings) != 2 or not readings[0] or readings[0] != readings[1]:
                return ()
            pair.append(readings[0])
    except (ImportError, OSError, RuntimeError, ValueError):
        return ()

    ring, alkene = map(Chem.MolFromSmiles, pair)
    if not ring or not alkene or not ring.HasSubstructMatch(Chem.MolFromSmarts("o1cccc1")):
        return ()
    if (alkene.GetRingInfo().NumRings()
            or len(alkene.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) != 1
            or not alkene.HasSubstructMatch(Chem.MolFromSmarts("N#C-C=C-C#N"))
            or any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(alkene))):
        return ()
    return tuple(pair)
