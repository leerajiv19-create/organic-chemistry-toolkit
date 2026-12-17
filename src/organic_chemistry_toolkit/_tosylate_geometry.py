"""Conservative reader for a right-facing cyclopentene with explicit H and OTs."""

import numpy as np
from scipy import ndimage


def _ots(glyphs):
    """Check the three printed glyphs, including the bends of the lowercase s."""
    o, t, s = glyphs
    h, w = o.shape
    if not (.65*h <= w <= 1.15*h and .8*h <= len(t) <= 1.2*h
            and .55*h <= t.shape[1] <= h and .5*h <= len(s) <= .85*h
            and .3*h <= s.shape[1] <= .8*h):
        return False
    hole = ndimage.binary_fill_holes(o) & ~o
    if not (hole[h//2, w//2] and .2 <= hole.mean() <= .65):
        return False
    stem = t[len(t)//4:]
    if not (t[:len(t)//4].mean(1).max() >= .8 and stem.mean(0).max() >= .9
            and stem[:, :2].mean() < .15 and stem[:, -2:].mean() < .15):
        return False
    upper, lower = s[len(s)//4], s[3*len(s)//4]
    return (upper[:s.shape[1]//2].any() and not upper[-2:].any()
            and lower[s.shape[1]//2:].any() and not lower[:2].any()
            and all(part.mean(1).max() >= .45 for part in np.array_split(s, 3)))


def _tosylate_geometry(image):
    """Return a structure only for the symmetric, explicitly labelled projection."""
    if image is None:
        return ""
    ink = np.asarray(image.convert("L")) < 155
    holes = ndimage.binary_fill_holes(ink) & ~ink
    regions, count = ndimage.label(holes)
    if count != 2:  # ring and O
        return ""
    ring = regions == (1 + np.argmax(np.bincount(regions.ravel())[1:]))
    y, x = ndimage.find_objects(ring, max_label=1)[0]
    h, w = ring[y, x].shape
    if h < 40 or not .87*h <= w <= 1.05*h:
        return ""

    # A regular pentagon has a vertical edge opposite the rightmost vertex.
    rows = ring[y, x]
    fraction = np.linspace(0, 1, h)
    left = np.interp(fraction, [0, .19, .81, 1], [.62, 0, 0, .62])
    right = np.interp(fraction, [0, .5, 1], [.62, 1, .62])
    if (np.max(abs(rows.argmax(1)/w - left)) > .09
            or np.max(abs(1 - rows[:, ::-1].argmax(1)/w - right)) > .09):
        return ""

    components, _ = ndimage.label(ink, np.ones((3, 3)))
    parts = []
    for i, (v, u) in enumerate(ndimage.find_objects(components), 1):
        if u.stop == image.width and u.start > x.stop + w and u.stop-u.start < .1*w:
            continue  # clipped edge of the neighboring prompt
        parts.append((u, v, components[v, u] == i))
    parts.sort(key=lambda p: p[0].start)
    if not 8 <= len(parts) <= 12:
        return ""
    outline, inner, *dashes, oxygen, tee, small_s = parts
    u, v, bar = inner
    if not (.025*w <= u.start-x.start <= .12*w and u.stop-x.start <= .16*w
            and .21*h <= v.start-y.start <= .31*h and .49*h <= len(bar) <= .61*h
            and bar.shape[1] <= .08*w and bar.mean() >= .52):
        return ""

    ox, oy, o = oxygen
    if not (.27*w <= ox.start-x.stop <= .48*w and .17*h <= len(o) <= .29*h
            and abs(oy.start-y.start) <= .09*h
            and all(abs(p[1].stop-oy.stop) <= .05*h for p in (tee, small_s))
            and max(tee[0].start-ox.stop, small_s[0].start-tee[0].stop) <= .07*w
            and _ots([o, tee[2], small_s[2]])):
        return ""

    # Detached hashes must run from the opposite vertex toward the O.
    cy = (y.start+y.stop)/2
    dx = (ox.start+ox.stop)/2 - x.stop
    slope = (oy.stop - cy)/dx
    offsets = []
    for u, v, dash in dashes:
        offset = (u.start+u.stop)/2 - x.stop
        if (abs((v.start+v.stop)/2 - cy - slope*offset) > .07*h
                or not .03*h <= len(dash) <= .2*h or dash.shape[1] > .14*w):
            return ""
        offsets.append(offset/dx)
    if not (0 < offsets[0] < .45 and .65 < offsets[-1] < .98
            and max(np.diff(offsets)) < .32):
        return ""

    # The solid wedge joins a printed H. Reject extra branches on the ring.
    u, v, body = outline
    if (abs(u.stop-ox.stop) > .08*w or abs(v.stop-y.stop) > .1*h
            or abs(v.start-y.start) > .1*h or u.start >= x.start):
        return ""
    yy, xx = np.nonzero(body)
    yy, xx = yy + v.start, xx + u.start
    outside = ndimage.distance_transform_edt(~ring)[yy, xx] > .1*h
    if np.any(outside & ((xx < x.stop) | (yy < cy-.07*h) | (yy > cy+.45*h))):
        return ""
    hydrogen = ink[round(cy+.16*h):round(cy+.38*h), ox.start:u.stop]
    if hydrogen.shape[1] < 6:
        return ""
    a, b, c = np.array_split(hydrogen, 3, axis=1)
    if (min(a.any(1).mean(), c.any(1).mean()) < .8 or b.mean() > .42
            or b.mean(1).max() < .8):
        return ""
    # Equivalent ring paths: the wedge does not define a stereocenter.
    return "Cc1ccc(S(=O)(=O)OC2CC=CC2)cc1"
