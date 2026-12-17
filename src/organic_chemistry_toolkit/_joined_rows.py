"""Two labelled intermediates joined by a bracket into one empty product box."""
import re

import numpy as np
from scipy import ndimage


def _join(ink, left, top, bottom):
    """Locate the connected bracket and shaft; require both hooks and a right arrowhead."""
    x0, y0 = left-190, top-55
    if min(x0, y0) < 0:
        return
    area = ink[y0:bottom+55, x0:left]
    for y, x in ndimage.find_objects(ndimage.label(area, np.ones((3, 3)))[0]):
        h, w = y.stop-y.start, x.stop-x.start
        if not (90 <= h <= 240 and 75 <= w <= 160 and 2 <= left-x0-x.stop <= 20):
            continue
        shape = area[y, x]
        stem = shape.sum(0).argmax()
        axis = shape.sum(1).argmax()
        if (not 5 <= stem <= 16 or not shape[:, stem].all()
                or not .4*h < axis < .6*h or not shape[axis, stem:].all()
                or not top+15 < y0+y.start+axis < bottom-15
                or not shape[:3, :stem].any(0).all() or not shape[-3:, :stem].any(0).all()
                or not shape[axis-7:axis-1, -14:].any() or not shape[axis+2:axis+8, -14:].any()
                or shape[:axis-8, stem+3:].any() or shape[axis+8:, stem+3:].any()):
            continue
        yield x0+x.start, y0+y.start, y0+y.stop


def _tosyl(ink, sulfur, methyl):
    """Require two S=O pairs, C–O–S linkage and a para-linked aromatic hexagon."""
    x, y = sulfur
    if x < 25 or y < 40 or y+40 >= len(ink) or not 95 < methyl-x < 125:
        return False
    for strip in (ink[y-19:y-9, x-9:x+10], ink[y+9:y+19, x-9:x+10]):
        if ndimage.label(strip.sum(0) >= 6)[1] != 2:
            return False
    if ink[y-2:y+3, x-18:x-9].any(0).sum() < 7:
        return False
    ring = ink[y-32:y+33, x+9:methyl-1]
    # Ring width is three fifths of the drawing between sulfur and the methyl label.
    r = ring.shape[1]*.30
    cx = (ring.shape[1]-1)/2
    padded = ndimage.maximum_filter(ring, size=5)
    for radius, edges in ((r, range(6)), (.80*r, (1, 3, 5))):
        angles = np.arange(7)*np.pi/3
        vertices = np.column_stack((cx+radius*np.cos(angles), 32-radius*np.sin(angles)))
        for i in edges:
            points = np.linspace(vertices[i], vertices[i+1], 15)[2:-2].round().astype(int)
            if not padded[points[:, 1], points[:, 0]].all():
                return False
    return all(ring[30:35, part].any(0).mean() > .75 for part in (slice(2, 19), slice(-19, -2)))


def _joined_rows(image, ink, spans, boxes, arrows):
    for left, top, right, bottom in boxes:
        for end, upper, lower in _join(ink, left, top, bottom):
            # Read only products of the two incoming arrows, never their starting alcohols.
            starts = []
            for level in (upper, lower):
                tails = [x.stop for y, x in arrows if abs(y.start-level) <= 12 and x.stop < end]
                if len(tails) != 1:
                    break
                starts.append(tails[0])
            if len(starts) != 2 or min(starts) >= end-90:
                continue

            def labels(start, level, tolerance):
                return sorted((round(a), round((b+d)/2), round(c), s) for a, b, c, d, s in spans
                              if start <= a and c < end and abs((b+d)/2-level) < tolerance)

            donor = labels(starts[0], upper, 22)
            ester = labels(starts[1], lower, 16)
            above, below = (labels(starts[1], lower+offset, 9) for offset in (-29, 29))
            a, b = ("".join(t[-1] for t in group) for group in (donor, ester))
            phenylalkoxide = re.fullmatch(r"Ph((?:CH2){1,6})ONa", a)
            tosylate = re.fullmatch(r"CH3((?:CH2){0,6})OSCH3", b)
            if (not phenylalkoxide or not tosylate or len(above) != 1 or len(below) != 1
                    or above[0][-1] != "O" or below[0][-1] != "O"
                    or any(not ink[v-5:v+6, u:w].any() for u, v, w, _ in donor+ester+above+below)
                    or [t[-1] for t in ester[-3:]] != ["S", "CH", "3"]):
                continue
            l, y, r, _ = ester[-3]
            x = (l+r)//2
            if (any(abs((t[0]+t[2])/2-x) > 3 for t in (above[0], below[0]))
                    or not _tosyl(ink, (x, y), ester[-2][0])):
                continue
            # Circled minus over O and plus over Na must agree with the PDF text.
            if donor[-1][-1] != "ONa":
                continue
            ox, oy, na, _ = donor[-1]

            def charge(cx, plus):
                mark = ink[oy-30:oy-10, cx-9:cx+9]
                if mark.shape != (20, 18):
                    return False
                core = mark[5:15, 5:13]
                return (mark.any(0).sum() >= 12 and mark.any(1).sum() >= 12
                        and core.sum(1).max() >= 5 and (core.sum(0).max() >= 5) == plus)

            if not (charge(ox+6, False) and charge(na+1, True)):
                continue
            partner = "[O-]" + "C"*(len(phenylalkoxide[1])//3) + "c1ccccc1"
            substrate = "C"*(1+len(tosylate[1])//3) + "OS(=O)(=O)c1ccc(C)cc1"
            note = f"{a} + alkyl tosylate. Na+ is a spectator. Verify both branches."
            alcohols = ["".join(t[-1] for t in labels(0, level, 14) if t[2] < start)
                        for level, start in zip((upper, lower), starts)]
            if alcohols == [a[:-2]+"H", b.split("S")[0]+"H"]:
                note += (" Possible preparations from the two alcohols: NaH to form the sodium alkoxide "
                         "(upper); TsCl with pyridine to form the tosylate (lower). "
                         "These suggestions are separate from the final coupling.")
            yield (image.crop((0, upper-70, right, lower+85)),
                   image.crop((starts[1], lower-42, end, lower+42)), substrate,
                   ("alkoxide/OTs", "", partner), note)
