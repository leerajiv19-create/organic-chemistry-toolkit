"""Check both perspective centers in labelled vicinal diaryl halide diagrams."""
import numpy as np
from rdkit import Chem
from scipy import ndimage


def _perspective(ink):
    """A horizontal C–C bond, two thin upper bonds and two expanding wedges."""
    labels, count = ndimage.label(ink, np.ones((3, 3)))
    if count > 100:
        return
    objects = ndimage.find_objects(labels)
    large = [(i, y, x) for i, (y, x) in enumerate(objects, 1) if y.stop-y.start >= 32]
    if len(large) != 1:
        return
    index, y, x = large[0]
    body = labels[y, x] == index
    center = body.sum(1).argmax()
    shaft = np.flatnonzero(body[center])
    length = len(shaft)
    if (not 26 <= length <= 65 or np.ptp(shaft) != length-1
            or not .45*length < center < .95*length
            or not .55*length < len(body)-center < 1.2*length):
        return
    half = (shaft[0]+shaft[-1])//2
    for side in (body[:, :half], body[:, half:][:, ::-1]):
        upper = side[:center-2]
        lower = side[center+3:-2]
        if not (upper.sum(1).max() <= 4 and upper.argmax(1)[-1]-upper.argmax(1)[0] > .14*length
                and lower.argmax(1)[0]-lower.argmax(1)[-1] > .23*length
                and lower.sum(1)[-6:].mean() > 1.6*lower.sum(1)[:6].mean()):
            return
    left, right = x.start+shaft[0], x.start+shaft[-1]
    for atom, direction in ((left, -1), (right, 1)):
        hashes = sorted((direction*((u.start+u.stop)/2-atom), v.stop-v.start, v.stop)
                        for v, u in objects if 0 < direction*((u.start+u.stop)/2-atom) < .89*length
                        and y.start+center < v.start < y.start+center+.36*length
                        and u.stop-u.start <= .15*length)
        if not (4 <= len(hashes) <= 8 and hashes[0][1] <= 2 and hashes[-1][1] >= 5
                and hashes[-1][0] > .57*length and all(a[1] <= b[1]+1 and a[2] < b[2]
                                                       for a, b in zip(hashes, hashes[1:]))):
            return
    return left, right, y.start+center


def _diaryl(image, spans):
    origin = image.info.get("row_origin")
    if not origin or not spans or not 100 <= image.width <= 300:
        return ""
    x, y = origin
    labels = sorted(((a+c)/2-x, (b+d)/2-y, s) for a, b, c, d, s in spans
                    if x <= (a+c)/2 < x+image.width and y <= (b+d)/2 < y+image.height)
    if sum(s == "Ph" for _, _, s in labels) != 2:
        return ""
    centers = _perspective(np.asarray(image.convert("L")) < 155)
    if not centers:
        return ""
    left, right, level = centers
    length = right-left
    tops = []
    for atom, sign in ((left, -1), (right, 1)):
        side = [(sign*(a-atom)/length, (b-level)/length, s) for a, b, s in labels
                if sign*(a-(left+right)/2) > 0]
        upper = [s for a, b, s in side if .05 < a < .8 and -1.4 < b < -.45]
        rear = [s for a, b, s in side if .9 < a < 1.7 and .1 < b < .65]
        front = [s for a, b, s in side if .08 < a < 1.5 and .75 < b < 1.65]
        if (len(side) != 2+len(front) or len(upper) != 1 or rear != ["Ph"]
                or "".join(front) not in {"H3C", "CH3"}):
            return ""
        tops.extend(upper)
    if tops.count("H") != 1 or not set(tops) <= {"H", "Cl", "Br", "I"}:
        return ""
    # Local coordinates: methyl toward us, aryl away. Swapping the upper
    # labels mirrors both centers, independent of any CIP priority order.
    halogen = next(s for s in tops if s != "H")
    mol = Chem.AddHs(Chem.MolFromSmiles(f"CC(c1ccccc1)C({halogen})(C)c1ccccc1"))
    frame = Chem.Conformer(mol.GetNumAtoms())
    hydrogen = next(a.GetIdx() for a in mol.GetAtomWithIdx(1).GetNeighbors() if a.GetAtomicNum() == 1)
    direction = -1 if tops[0] == "H" else 1
    for center, above, front, rear in ((1, hydrogen, 0, 2), (8, 9, 10, 11)):
        frame.SetAtomPosition(center, (direction*.5, 0., 0.))
        frame.SetAtomPosition(above, (direction*.85, 1., 0.))
        frame.SetAtomPosition(front, (direction*.9, -.8, 1.))
        frame.SetAtomPosition(rear, (direction*1.3, -.3, -1.))
        direction *= -1
    mol.AddConformer(frame)
    Chem.AssignAtomChiralTagsFromStructure(mol)
    if not all(mol.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for i in (1, 8)):
        return ""
    return Chem.MolToSmiles(Chem.RemoveHs(mol))
