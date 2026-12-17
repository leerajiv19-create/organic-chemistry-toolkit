"""Perspective vinyl–CH(alkyl)2 drawings with inline hydrogen and a Pd/C arrow."""

import numpy as np
from rdkit import Chem
from scipy import ndimage


def _bonds(mask, x, y, unit):
    """Check every non-letter component, in central-C heights from the center."""
    components, count = ndimage.label(mask, np.ones((3, 3)))
    if not 8 <= count <= 10:
        return False
    double, hashes = [], []
    up = side = wedge = False
    for i, (v, u) in enumerate(ndimage.find_objects(components), 1):
        a = ((u.start+u.stop)/2-x)/unit
        b = ((v.start+v.stop)/2-y)/unit
        w, h = (u.stop-u.start)/unit, (v.stop-v.start)/unit
        body = components[v, u] == i
        if -5 < a < -3.7 and -.15 < b < .95 and .7 < w < 1.4 and h < .22 and body.mean() > .7:
            double.append(b)
        elif -1.7 < a < -.5 and 0 < b < .6 and w < .3 and h < .55:
            hashes.append((a, h))
        elif abs(a) < .2 and -1.5 < b < -.8 and w < .23 and .6 < h < 1.2:
            up = True
        elif .8 < a < 1.5 and .25 < b < .85 and .4 < w < .95 and .15 < h < .55:
            side = body[0].argmax() < body[-1].argmax()
        elif -.95 < a < -.35 and .95 < b < 1.65 and .38 < w < .95 and .8 < h < 1.5:
            widths = body.sum(axis=1)
            third = len(widths)//3
            drift = np.where(body[:third])[1].mean() - np.where(body[-third:])[1].mean()
            wedge = (drift > .17*unit
                     and widths[-third:].mean() > 1.65*widths[:third].mean()
                     and widths.max() >= .33*unit)
        else:
            return False
    hashes.sort()
    return (up and side and wedge and len(double) == 2 and .3 < abs(double[1]-double[0]) < .7
            and len(hashes) == count-5 and hashes[0][0] < -1.25 and hashes[-1][0] > -.95
            and hashes[0][1] > 2*hashes[-1][1]
            and all(.16 < c-a < .55 and h >= k for (a, h), (c, k) in zip(hashes, hashes[1:])))


def _substrate(mask, labels, x, y, unit, direction):
    """Normalize a reflected layout without reversing the text within a group."""
    if direction < 0:
        mask = mask[:, ::-1]
        x = mask.shape[1]-x
    groups = {name: [] for name in ("top", "side", "hydrogen", "terminal", "vinyl")}
    for left, top, right, bottom, text in sorted(labels):
        a = (left+right)/2
        a = ((a if direction > 0 else mask.shape[1]-a)-x)/unit
        b = ((top+bottom)/2-y)/unit
        if -.6 < a < 4.9 and -3.1 < b < -1.55:
            name = "top"
        elif 1.6 < a < 6.8 and .55 < b < 1.85:
            name = "side"
        elif -1.65 < a < -.65 and 2 < b < 3.25:
            name = "hydrogen"
        elif -8.2 < a < -5.25 and -.2 < b < .95:
            name = "terminal"
        elif -3.6 < a < -1.8 and .2 < b < 1.15:
            name = "vinyl"
        else:
            return ""
        groups[name].append(text)
    groups = {k: "".join(v) for k, v in groups.items()}
    if (groups["hydrogen"] != "H" or groups["terminal"] not in {"H2C", "CH2"}
            or groups["vinyl"] not in {"CH", "HC"}):
        return ""
    alkyl = {"CH3": "C", "H3C": "C", "CH2CH3": "CC", "H3CH2C": "CC"}
    top, side = (alkyl.get(groups[k]) for k in ("top", "side"))
    if not top or not side or top == side or not _bonds(mask, x, y, unit):
        return ""
    # Vinyl behind, H toward us. With vinyl on the left, vinyl → side → top
    # is counterclockwise on paper; invert because the fourth ligand is forward.
    tag = "@@" if direction > 0 else "@"
    return Chem.CanonSmiles(f"C=C[C{tag}H]({side}){top}")


def _condensed_rows(image, ink, spans, arrows):
    """Yield reviewed-row tuples only for a complete isolated printed reaction."""
    if not any(s[-1] == "+" for s in spans):
        return
    for ys, xs in arrows:
        level = (ys.start+ys.stop)/2
        centers = [(a, b, c, d, s) for a, b, c, d, s in spans
                   if s == "C" and c < xs.start and 11 <= d-b <= 22 and abs((b+d)/2-level) < d-b]
        for center in centers:
            a, b, c, d, _ = center
            x, y, unit = (a+c)/2, (b+d)/2, d-b
            start, end = int(y-3.25*unit), int(y+3.5*unit)
            if (start < 0 or end > image.height or ink[start:end, xs.stop:].any()
                    or ink[ys.stop:end, xs].any() or ink[start:start+2].any() or ink[end-2:end].any()):
                continue
            row = sorted(s for s in spans if start <= (s[1]+s[3])/2 < end)
            plus = [l for l, t, r, z, text in row if text == "+" and abs((t+z)/2-level) < unit]
            if len(plus) != 1 or plus[0] <= x+4*unit or plus[0] >= xs.start:
                continue
            cut = int(plus[0]-.5*unit)
            inline = "".join(s for l, t, r, z, s in row
                             if cut <= l < r < xs.start and abs((t+z)/2-level) < unit)
            above = "".join(s for l, t, r, z, s in row
                            if xs.start <= l < r <= xs.stop and z <= ys.start+1)
            conditions = "".join(s[-1] for s in row if s[0] >= cut)
            if inline != "+H2" or above != "Pd/C" or conditions != inline+above:
                continue
            mask = ink[start:end, :xs.stop].copy()
            mask[ys.start-start:ys.stop-start, xs] = False
            for l, t, r, z, _ in row:
                area = mask[max(0, int(t)-start-1):int(z)-start+2, max(0, int(l)-1):int(r)+2]
                if not area.any():
                    break
                area[:] = False
            else:
                if mask[:, cut:].any():
                    continue
                labels = [(l, t-start, r, z-start, text) for l, t, r, z, text in row
                          if (l, t, r, z, text) != center and l < cut]
                for direction in (1, -1):
                    smi = _substrate(mask[:, :cut], labels, x, y-start, unit, direction)
                    if smi:
                        yield (image.crop((0, start, xs.stop, end)), image.crop((0, start, cut, end)),
                               smi, ("H2/Pd-C", "", ""), "H2 over Pd/C; check vinyl hash and H wedge")
                        break
