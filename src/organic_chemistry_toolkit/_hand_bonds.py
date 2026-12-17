"""Review-only geometric readings of isolated line drawings."""

import numpy as np
from rdkit import Chem
from scipy import ndimage as ndi
from scipy.spatial import ConvexHull


def _parts(mask, minimum):
    labels, count = ndi.label(mask, np.ones((3, 3)))
    sizes = np.bincount(labels.ravel(), minlength=count + 1)
    objects = ndi.find_objects(labels)
    result = []
    for i in sizes.argsort()[::-1]:
        if sizes[i] < minimum or len(result) >= 16:
            break
        if i:
            y, x = objects[i-1]
            result.append(np.argwhere(labels[y, x] == i)[:, ::-1] + (x.start, y.start))
    return result


def _ring(mask):
    gap = max(2, round(min(mask.shape) * .035))
    ink = np.pad(mask, gap + 2)
    blocked = ndi.distance_transform_edt(~ink) <= gap
    holes = _parts(ndi.binary_fill_holes(blocked) & ~blocked, mask.size * .04)
    if len(holes) != 1:
        return
    points = holes[0] - (gap + 2)
    if np.ptp(points, axis=0).min() < 5 or np.linalg.matrix_rank(points-points[0]) < 2:
        return
    hull = ConvexHull(points)
    scale = hull.volume ** .5
    poly = points[hull.vertices].astype(float)
    while len(poly) > 4:
        a, b = np.roll(poly, 1, axis=0), np.roll(poly, -1, axis=0)
        dx, dy = (b - a).T
        x, y = (poly - a).T
        depth = abs(dx*y - dy*x) / np.hypot(dx, dy)
        if depth.min() > .078 * scale:
            break
        poly = np.delete(poly, depth.argmin(), axis=0)
    base = np.ones_like(mask)
    base[tuple(points.T[::-1])] = False
    dist = ndi.distance_transform_edt(base)
    return poly, scale, dist - gap


def _parallel(mask, a, b, offsets, start=.15, stop=.85):
    """Count separated ink runs in transverse slices of a prospective bond."""
    dx, dy = b - a
    normal = np.array([dy, -dx]) / np.hypot(dx, dy)
    line = a + np.linspace(start, stop, 21)[:, None, None] * (b-a)
    points = line + np.arange(*offsets)[:, None] * normal
    slices = ndi.map_coordinates(mask, points.T[::-1], order=0).T
    runs = np.sum(slices[:, 1:] & ~slices[:, :-1], axis=1)
    return np.mean(runs == 2)


def _norm(v):
    return np.linalg.norm(v, axis=-1)


def _fork(stroke, root, scale):
    """A Y has two distant tips and a junction on all three ink paths."""
    tips = stroke[_norm(stroke-root) > .62 * scale]
    if not len(tips):
        return False
    a = tips[_norm(tips-root).argmax()]
    b = tips[_norm(tips-a).argmax()]
    ends = np.array([stroke[_norm(stroke-root).argmin()], a, b])
    junction = stroke[_norm(stroke[:, None]-ends).sum(1).argmin()]
    arms = ends-junction
    if _norm(arms).min() < .19*scale or _norm(arms).max() > .86*scale:
        return False
    samples = junction + np.linspace(.1, .9, 8)[:, None, None] * arms
    return _norm(samples[:, :, None]-stroke).min(-1).max() < .10*scale


def _methyl(glyphs):
    """Require three inline glyphs with an open C and lowered final digit."""
    if len(glyphs) not in (3, 4):
        return False
    c, *middle_parts, digit = sorted(glyphs, key=lambda t: t[:, 0].min())
    h = np.vstack(middle_parts)
    x, y = c.min(0)
    w, height = np.ptp(c, axis=0)
    middle = c[abs(c[:, 1]-y-height/2) < height*.15]
    return (len(middle) and middle[:, 0].max() < x + .8*w
            and .6*height < np.ptp(h[:, 1]) < 1.6*height
            and abs(h[:, 1].min()-y) <= height*.5
            and digit[:, 1].mean() > h[:, 1].mean() + .15*height
            and digit[:, 0].max()-x < 4*height)


def _read_ring(mask, main, parts, poly, scale, dist):
    size = len(poly)
    if size not in (5, 6):
        return []
    scores = [_parallel(mask, a, b, (-.18*scale, .38*scale))
              for a, b in zip(poly, np.roll(poly, -1, axis=0))]
    doubles = [i for i, score in enumerate(scores) if score > .55]
    if len(doubles) > 1:
        return []
    # Ignore isolated margin fragments, but keep interior parallel strokes
    # separate from atom labels.
    labels = []
    for p in parts:
        if (p.min(0) == 0).any() or (p.max(0) == np.array(mask.shape[::-1])-1).any():
            continue
        if np.median(dist[tuple(p.T[::-1])]) < .12*scale:
            if not doubles:
                return []
        else:
            labels.append(p)
    strokes = _parts(main & (dist > .16*scale), .006*scale**2)
    branches = [[] for _ in poly]
    if not labels and doubles:
        forks = _parts(main & (dist > .24*scale), .025*scale**2)
        if len(forks) != 1:
            return []
        fork = forks[0]
        site = _norm(fork[:, None]-poly).min(0).argmin()
        if not _fork(fork, poly[site], scale):
            return []
        branches[site].append("C(C)C")
    else:
        # A closed small glyph alone is insufficient evidence of oxygen:
        # require two parallel lines pointing to it from a ring vertex.
        oxygen = []
        for p in labels:
            glyph = np.zeros_like(mask)
            glyph[tuple(p.T[::-1])] = True
            glyph = ndi.binary_closing(glyph, iterations=2)
            if (ndi.binary_fill_holes(glyph) & ~glyph).sum() < .12*len(p):
                continue
            center = p.mean(0)
            site = _norm(poly-center).argmin()
            if _parallel(main, poly[site], center, (-.21*scale, .21*scale), .29, .72) > .5:
                oxygen.append((site, p))
        if len(oxygen) != 1:
            return []
        keto, atom = oxygen[0]
        branches[keto].append("=O")
        remaining = [p for p in labels if p is not atom]
        for stroke in strokes:
            # Project the branch back toward the ring, allowing for two
            # substituents starting slightly apart at a distorted corner.
            radii = _norm(stroke-poly.mean(0))
            base = stroke[radii.argmin()]
            tip = stroke[radii.argmax()]
            site = _norm(poly-(base + .45*(base-tip))).argmin()
            if site == keto or _norm(np.ptp(stroke, axis=0)) < .16*scale:
                continue
            if not remaining:
                return []
            first = min(remaining, key=lambda p: _norm(p-tip).min())
            height = np.ptp(first[:, 1])
            group = [p for p in remaining if abs(p[:, 1].mean()-first[:, 1].mean()) < height]
            if not _methyl(group) or _norm(first-tip).min() > .32*scale:
                return []
            remaining = [p for p in remaining if all(p is not g for g in group)]
            branches[site].append("C")
        if remaining:
            return []

    smiles = ""
    for i, groups in enumerate(branches):
        used = sum(2 if g == "=O" else 1 for g in groups)
        if used + (i in doubles) + ((i-1) % size in doubles) > 2:
            return []
        smiles += "C" + ("1" if not i else "")
        smiles += "".join(f"({g})" for g in groups)
        if i in doubles:
            smiles += "="
    return [Chem.CanonSmiles(smiles+"1")]


def _pair(mask):
    """Find the longest overlapping pair of separated straight ink runs."""
    best = .24 * max(mask.shape)
    result = None
    for angle in range(0, 180, 5):
        view = ndi.rotate(mask, angle, order=0)
        y, x = np.where(np.diff(np.pad(view.astype(np.int8), ((0, 0), (1, 1))), axis=1))
        runs = [(a, b, row) for a, b, row in zip(x[::2], x[1::2], y[::2])
                if b-a >= best]
        for j, (a, b, row) in enumerate(runs):
            for c, d, other in runs[:j]:
                left, right = max(a, c), min(b, d)
                width = right-left
                if width <= best or not .11*width < row-other < .47*width:
                    continue
                if view[other:row, left:right].mean(1).min() > .2:
                    continue
                best = width
                result = view, left, right, other, row
    return result


def _alkene(mask):
    """Read only short, non-stereogenic alkenes with simple alkyl arms."""
    pair = _pair(mask)
    if pair is None:
        return []
    view, left, right, upper, lower = pair
    width = right-left
    margin = round(.14*width)
    extra = round(.23*width)
    view[max(0, upper-margin):lower+margin, max(0, left-extra):right+extra] = False
    groups = [[], []]
    for arm in _parts(view, .018*width**2):
        roots = np.array([[left, upper], [left, lower], [right, upper], [right, lower]])
        distances = _norm(arm[:, None]-roots)
        index = distances.min(0).argmin()
        if distances[:, index].min() > .43*width:
            return []
        root = roots[index]
        end = arm[distances[:, index].argmax()]
        delta = end-root
        length = _norm(delta)
        if not .55*width < length < 2.4*width:
            return []
        normal = np.array([delta[1], -delta[0]]) / length
        depth = abs((arm-root) @ normal)
        chain = [root, end]
        if depth.max() > .25*width:
            chain.insert(1, arm[depth.argmax()])
        for a, b in zip(chain, chain[1:]):
            if not .48*width < _norm(a-b) < 1.65*width:
                return []
            samples = np.linspace(a, b, 17)[4:-1]
            if _norm(samples[:, None]-arm).min(1).max() > .17*width:
                return []
        groups[index//2].append("C" * (len(chain)-1))
    if sum(map(len, groups)) not in (2, 3) or max(map(len, groups)) != 2:
        return []
    if all(groups) and all(len(set(side)) == len(side) for side in groups):
        return []  # E/Z would need independent assignment
    return [Chem.CanonSmiles("=".join("C" + "".join(f"({g})" for g in side)
                                      for side in groups))]


def _suggest(image) -> list[str]:
    """Suggest a reading for manual review; never infer wedge stereochemistry."""
    gray = image.convert("L")
    gray.thumbnail((640, 640))
    if min(gray.size) < 24:
        return []
    mask = np.asarray(gray) < 205
    if not .01 < mask.mean() < .25:
        return []
    parts = _parts(mask, max(12, .0007*mask.size))
    if not parts or len(parts) >= 14:
        return []
    main = np.zeros_like(mask)
    main[tuple(parts[0].T[::-1])] = True
    ring = _ring(main)
    if ring:
        return _read_ring(mask, main, parts[1:], *ring)
    if len(parts) <= 3 and max(mask.shape) <= 400:
        return _alkene(mask)
    return []


def _loop(mask, part):
    glyph = np.zeros_like(mask)
    glyph[tuple(part.T[::-1])] = True
    if (ndi.binary_fill_holes(glyph) & ~glyph).sum() > .12*len(part):
        return True
    glyph = ndi.binary_closing(glyph, iterations=2)
    return (ndi.binary_fill_holes(glyph) & ~glyph).sum() > .12*len(part)


def _formyl(mask, outside, gray, recognize):
    """Look for an explicit C–H below two strokes leading to an oxygen."""
    if len(outside) != 6:
        return False
    upper = sorted(outside, key=lambda p: p[:, 1].mean())
    oxygen = upper[0]
    if not _loop(mask, oxygen):
        return False
    carbon, dash, hydrogen = sorted(upper[3:], key=lambda p: p[:, 0].mean())
    if np.ptp(dash[:, 0]) < 2 * np.ptp(dash[:, 1]):
        return False
    a, b = carbon.mean(0), oxygen.mean(0)
    length = _norm(b-a)
    if length < 12 or _parallel(mask, a, b, (-.24*length, .24*length), .3, .72) < .5:
        return False
    line = np.vstack([carbon, dash, hydrogen])
    x, y = line.min(0)
    r, bottom = line.max(0)+1
    return "C-H" in recognize(gray.crop((x, y, r, bottom)))


def _labeled_ring(image, recognize):
    """One external label on a six-membered aromatic ring or cyclic ketone."""
    gray = image.convert("L")
    gray.thumbnail((640, 640))
    mask = np.asarray(gray) < 205
    if min(gray.size) < 40 or not .01 < mask.mean() < .25:
        return []
    parts = _parts(mask, max(12, .0007 * mask.size))
    if not 3 <= len(parts) <= 13:
        return []
    main = np.zeros_like(mask)
    main[tuple(parts[0].T[::-1])] = True
    ring = _ring(main)
    if not ring:
        # A gap at a corner can leave one side disconnected.
        main[tuple(parts[1].T[::-1])] = True
        ring = _ring(main)
    if not ring:
        return []
    poly, scale, dist = ring
    if len(poly) not in (5, 6):
        return []
    inside, outside = [], []
    for p in parts[1:]:
        level = np.median(dist[tuple(p.T[::-1])]) / scale
        if level > .22:
            outside.append(p)
        elif level < -.02:
            inside.append(p)
    if not outside:
        return []
    scores = np.array([_parallel(mask, a, b, (-.18*scale, .38*scale))
                       for a, b in zip(poly, np.roll(poly, -1, axis=0))])
    aromatic = False
    if len(poly) == 6:
        if len(inside) == 1 and scores.max() < .3:
            # Aromatic circle in the middle of the cavity.
            loop = np.zeros_like(main)
            loop[tuple(inside[0].T[::-1])] = True
            loop = ndi.binary_closing(loop, iterations=2)
            aromatic = ((_norm(inside[0].mean(0) - poly.mean(0)) < .25*scale)
                        and (ndi.binary_fill_holes(loop) & ~loop).sum() > .02*scale**2)
        elif len(inside) >= 2:
            aromatic = any(min(scores[k::2]) > .35 and max(scores[1-k::2]) < .55
                           and scores[k::2].mean() > .65 for k in (0, 1))
    keto = None
    if not aromatic:
        if scores.max() > .35:
            return []
        for p in outside.copy():
            if not _loop(main, p):
                continue
            center = p.mean(0)
            site = _norm(poly-center).argmin()
            if _parallel(main, poly[site], center, (-.21*scale, .21*scale), .29, .72) > .5:
                if keto is not None:
                    return []
                keto = site
                outside = [q for q in outside if q is not p]
        if keto is None:
            return []
    if not 2 <= len(outside) <= 6:
        return []
    letters = np.vstack(outside)
    x, y = letters.min(0)
    r, b = letters.max(0) + 1
    if main[y:b, x:r].any() or not .55 < (r-x)/(b-y) < 4:
        return []
    # Require a bond extending from the ring toward the detached group.
    tips = np.argwhere(main & (dist > .16*scale))[:, ::-1]
    if not len(tips):
        return []
    gap = np.linalg.norm(np.maximum(np.maximum([x, y]-tips, tips-[r, b]), 0), axis=1)
    if gap.min() > .45*scale:
        return []
    site = _norm(poly - tips[gap.argmin()]).argmin()
    if site == keto:
        return []
    if aromatic and _formyl(mask, outside, gray, recognize):
        return ["O=Cc1ccccc1"]
    groups = {"CN": "C#N", "COOH": "C(=O)O", "NH2": "N", "OH": "O",
              "Br": "Br", "Cl": "Cl", "CH3": "C", "OCH3": "OC"}
    keys = set(recognize(gray.crop((x, y, r, b)))) & groups.keys()
    if not keys and _methyl(outside):
        keys = {"CH3"}
    if len(keys) != 1:
        return []
    group = groups[keys.pop()]
    if aromatic:
        return [Chem.CanonSmiles("c1ccccc1" + group)]
    atoms = ["C" + ("1" if not i else "") +
             ("(=O)" if i == keto else f"({group})" if i == site else "")
             for i in range(len(poly))]
    options = [Chem.CanonSmiles("".join(atoms) + "1")]
    # A strongly elongated edge can hide a nearly collinear vertex. Offer
    # the alternative only on an unsubstituted, single-bonded ring path.
    lengths = _norm(np.roll(poly, -1, axis=0) - poly)
    long = int(lengths.argmax())
    if (len(poly) == 5 and lengths[long] > 1.35*np.median(lengths)
            and not {long, (long+1) % 5}.intersection({site, keto})):
        atoms.insert(long + 1, "C")
        options.append(Chem.CanonSmiles("".join(atoms) + "1"))
    return options
