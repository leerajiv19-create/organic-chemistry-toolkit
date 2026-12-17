"""Independent pixel veto for a narrow, upright printed cycloaddition layout."""

import re

import numpy as np
from rdkit import Chem
from scipy import ndimage
from scipy.spatial import cKDTree

from . import _reaction_rows as rows
from ._paired_drawing import _label, _separator


def _parts(ink):
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if count > 6:
        return []
    return [np.argwhere(labels == i)[:, ::-1] for i in range(1, count+1)]


def _strokes(points, segments, length):
    """Check coverage both ways: every bond must exist and explain all ink."""
    model = np.concatenate([np.linspace(a, b, 65) for a, b in segments])
    return (cKDTree(points).query(model)[0].max() <= .045 + .5/length
            and cKDTree(model).query(points)[0].max() <= .065 + .5/length)


def _furan(ink):
    parts = _parts(ink)
    if len(parts) != 4:
        return None
    # The long connected stroke runs from one oxygen bond around to the other.
    outer, *rest = sorted(parts, key=len, reverse=True)
    oxygen = max(rest, key=lambda p: p[:, 0].max())
    length = np.ptp(outer[:, 1]) / 1.66
    if length < 24:
        return None
    origin = (outer[:, 0].min() + .03*length,
              (outer[:, 1].min() + outer[:, 1].max())/2)
    # Regular pentagon with one vertical edge; reflect the two C=C strokes.
    edges = [((0, -.5), (0, .5))]
    for side in (-1, 1):
        corner = (.951, .809*side)
        edges.extend([((0, .5*side), corner), (corner, (1.33, .29*side)),
                      ((.21, .35*side), (.84, .55*side))])
    carbon = np.concatenate([p for p in parts if p is not oxygen])
    if not _strokes((carbon-origin)/length, edges, length):
        return None
    # O must be a closed loop centred on the missing fifth vertex.
    mask = np.zeros_like(ink)
    mask[oxygen[:, 1], oxygen[:, 0]] = True
    hole = ndimage.binary_fill_holes(mask) ^ mask
    radius = np.linalg.norm((oxygen-origin)/length - (1.539, 0), axis=1)
    if hole.sum() < .04*length**2 or radius.min() < .09 or radius.max() > .29:
        return None
    return length


def _nitrile(image, glyphs, text, length):
    """Locate the carbon, rejecting a reversed label even if OCR agrees."""
    letters = sorted(glyphs, key=lambda p: p[:, 0].min())
    first, second = letters
    gap = second[:, 0].min() - first[:, 0].max()
    if not 0 < gap < .17*length or abs(first[:, 1].min()-second[:, 1].min()) > .08*length:
        return None
    for char, points in zip(text, letters):
        width, height = np.ptp(points, axis=0)
        if not (.22*length < width < .55*length and .3*length < height < .58*length):
            return None
        x, y = ((points-points.min(axis=0)) / (width, height)).T
        middle = x[(y > .34) & (y < .66)]
        # C opens to the right; N has a right stem and a diagonal.
        if not len(middle) or middle.min() > .24:
            return None
        if char == "C":
            if middle.max() > .45:
                return None
            carbon = (points.min(axis=0) + points.max(axis=0))/2
        elif middle.max() < .75 or not np.any(abs(middle-.5) < .2):
            return None
    points = np.concatenate(letters)
    x, y = (slice(axis.min(), axis.max()+1) for axis in points.T)
    if _label(image, x, y) == [text]:
        return carbon


def _alkene(image, length):
    parts = _parts(np.asarray(image.convert("L")) < 155)
    if len(parts) not in (5, 6):
        return False
    # One or both alkene strokes can touch the adjoining single bonds.
    bonds = [p for p in parts if np.ptp(p[:, 0]) > .6*length]
    letters = sorted((p for p in parts if np.ptp(p[:, 0]) <= .6*length),
                     key=lambda p: p[:, 1].min())
    if len(letters) != 4:
        return False
    upper = _nitrile(image, letters[:2], "CN", length)
    left = _nitrile(image, letters[2:], "NC", length)
    if upper is None or left is None:
        return False
    points = np.concatenate(bonds)
    # Recover the substituted vertex by projecting back one trigonal bond
    # from the terminal methyl. Both C labels must lie on the same side of
    # the slanting double bond, each on its own attachment axis.
    tip = points[points[:, 0] == points[:, 0].max()].mean(axis=0)
    origin = tip - length*np.array([.866, .5])
    if (np.linalg.norm((upper-origin)/length - (0, -1)) > .13
            or np.linalg.norm((left-origin)/length - (-1.732, 0)) > .13):
        return False
    edges = [((0, 0), (.866, .5)),                   # methyl
             ((0, 0), (0, -.6)),                    # upper C
             ((-.866, .5), (-1.386, .2)),           # left C
             ((-.92, .42), (0, -.11)),
             ((-.78, .56), (.08, .06))]
    if len(bonds) == 2:
        # Only the inner parallel stroke can be detached, not a broken arm.
        inner = min(bonds, key=len)
        if not _strokes((inner-origin)/length, edges[-1:], length):
            return False
    return _strokes((points-origin)/length, edges, length)


def _confirmed_pair(image, top, bottom, pair):
    """Confirm only an exact furan + Z methyl dicyanoalkene preview."""
    if (image is None or top is None or bottom is None
            or not isinstance(pair, tuple) or len(pair) != 2
            or not all(isinstance(s, str) for s in pair)):
        return False
    try:
        mols = [Chem.MolFromSmiles(s) for s in pair]
        if not all(mols) or [Chem.MolToSmiles(m) for m in mols] != [
                "c1ccoc1", "C/C(C#N)=C/C#N"]:
            return False
        ink = np.asarray(image.convert("L")) < 155
        plus = _separator(ink)
        if plus is None or ink[[0, -1]].any() or ink[:, [0, -1]].any():
            return False
        size = plus.stop-plus.start
        spans = rows._bands(ink[:, :plus.start].any(axis=0), size)
        if len(spans) not in (1, 2):
            return False
        if len(spans) == 2:
            start = (spans[0].stop+spans[1].start)//2
            y, x = ndimage.find_objects(ink[:, :start].astype(int))[0]
            if max(x.stop-x.start, y.stop-y.start) > 2*size:
                return False
            label = _label(image, x, y)
            if len(label) != 1 or not re.fullmatch(r"[a-z]\)", label[0]):
                return False
        length = _furan(ink[:, spans[-1]])
        if length is None or not 2*size <= length <= 4*size:
            return False
        right = image.crop((plus.stop, 0, image.width, image.height))
        return bool(_alkene(right, length)
                    and rows._texts(top) == ["mildheating"]
                    and rows._texts(bottom) == ["(irreversibleconditions)"])
    except (ImportError, OSError, RuntimeError, ValueError):
        return False
