"""Review-only readings of an upright, perspective-drawn bromonorbornane."""

import numpy as np
from rdkit import Chem
from scipy import ndimage as ndi


def _bromine(b, r):
    """Two stacked counters and a stem, then a shorter open shoulder."""
    h, w = b.shape
    rh, rw = r.shape
    if not (h >= 12 and .5*h < w < h and .55*h < rh < .9*h and .3*rh < rw < .85*rh):
        return False
    holes, n = ndi.label(ndi.binary_fill_holes(b) & ~b)
    if n != 2 or ndi.binary_fill_holes(r).sum() != r.sum():
        return False
    upper, lower = ndi.find_objects(holes)
    return (upper[0].stop <= lower[0].start and upper[0].stop >= .3*h
            and lower[0].start <= .7*h and b[:, :w//2].all(0).any()
            and r[:, :rw//2].all(0).any() and r[:rh//3, -1].any()
            and not r[rh//3:3*rh//4, -rw//3:].any())


def _bridge_previews(image):
    sketch = _bridge_sketch(image)
    return [Chem.MolToSmiles(sketch[0])] if sketch else []


def _bridge_sketch(image):
    """Require an isolated Br and a single interrupted crossing; never infer stereo."""
    if min(image.size) < 48 or max(image.size) > 1500:
        return []
    ink = np.asarray(image.convert("L")) < 145
    labels, count = ndi.label(ink, np.ones((3, 3)))
    if count != 3:
        return []
    (y, x), (by, bx), (ry, rx) = ndi.find_objects(labels)
    body = ink[y, x]
    h, w = body.shape
    if not (w >= 55 and .8*w < h < 1.4*w and 0 < by.start-y.stop < .13*w
            and .12*w < by.stop-by.start < .32*w and 0 < rx.start-bx.stop < .08*w
            and abs(ry.stop-by.stop) < .04*w and _bromine(ink[by, bx], ink[ry, rx])):
        return []
    # The crossing cuts the rear perimeter, leaving one closed front face.
    holes, n = ndi.label(ndi.binary_fill_holes(body) & ~body)
    if n != 1 or np.count_nonzero(holes) < .08*w*h:
        return []

    # Follow the uninterrupted bridge from the apex and the C-Br stub
    # from its free end. Estimate the other vertices by parallel projection.
    depth = (~body).argmax(axis=0)
    cx = int(depth.argmax())
    cy = int(depth[cx]) - 1
    tx = np.median(np.flatnonzero(body[-1]))
    if not (.28*w < cx < .48*w and .45*h < cy < .74*h and .65*w < tx < .92*w
            and abs(tx + x.start - (bx.start+bx.stop)/2) < .09*w):
        return []
    front_y = np.median(np.flatnonzero(body[:, 0]))
    back_y = np.median(np.flatnonzero(body[:, -1]))
    shift = np.array([w-1-tx, back_y-front_y])
    if not (.21*w < -shift[1] < .5*w and .14*w < h-front_y < .46*w
            and .09*w < front_y-cy < .3*w):
        return []
    front = np.array([[0, front_y], [cx, cy], [tx, front_y]])
    vertices = np.vstack((front, front+shift, [cx, 0], [tx, h-1]))
    # Six perimeter bonds, two bridge bonds, one terminal substituent.
    edges = [(0, 1), (1, 2), (2, 5), (5, 4), (4, 3), (3, 0),
             (1, 6), (6, 4), (2, 7)]
    distance = ndi.distance_transform_edt(~body)
    model = np.zeros_like(body)
    for i, j in edges:
        line = np.linspace(vertices[i], vertices[j], w+1)
        if (i, j) == (4, 3):
            # The rear bond must visibly stop and resume across the bridge.
            dx = line[:, 0]-cx
            if not (dx.min() < -.1*w and dx.max() > .1*w):
                return []
            for side in (-1, 1):
                gap = line[(side*dx > .02*w) & (side*dx < .095*w)]
                if ndi.map_coordinates(distance, gap.T[::-1], order=1).max() < .019*w:
                    return []
            line = line[abs(dx) > .075*w]
        iy, ix = np.rint(line).astype(int).T[::-1]
        if (iy.min() < 0 or iy.max() >= h or ix.min() < 0 or ix.max() >= w
                or distance[iy, ix].max() > .032*w):
            return []
        model[iy, ix] = True
    # Reject additional bonds, including parallel strokes and extra branches.
    if ndi.distance_transform_edt(~model)[body].max() > .052*w:
        return []
    graph = Chem.RWMol()
    for _ in vertices[:-1]:
        graph.AddAtom(Chem.Atom("C"))
    graph.AddAtom(Chem.Atom("Br"))
    for i, j in edges:
        graph.AddBond(i, j, Chem.BondType.SINGLE)
    return graph, vertices, body


def _bridge_stereo(image):
    """Optional perspective interpretation; never an automatic agreement vote."""
    sketch = _bridge_sketch(image)
    if not sketch:
        return ""
    graph, vertices, body = sketch
    h, w = body.shape
    # Check the actual stub, not just its fitted (necessarily vertical) line.
    # Require a plain continuous stroke of the same weight as the bridge.
    cx = int(vertices[1, 0])
    weight = body[round(.2*h), cx-w//20:cx+w//20+1].sum()
    stub = body[round(vertices[2, 1]+.055*w):]
    if len(stub) < .12*w or weight < 2:
        return ""
    widths = stub.sum(axis=1)
    if (widths.min() < .65*weight or widths.max() > 1.5*weight
            or stub[:, [0, -1]].any()
            or np.any(np.count_nonzero(np.diff(stub, axis=1), axis=1) != 2)):
        return ""
    centers = stub.argmax(axis=1) + (widths-1)/2
    if np.ptp(centers) > .012*w:
        return ""
    observed = np.array([centers[-1]-centers[0], len(stub)-1])
    return _project_stereo(graph, vertices, observed)


def _project_stereo(graph, vertices, observed):
    """Resolve the two possible sites from a checked crossing and bond ray."""
    w = np.ptp(vertices[:7, 0]) + 1
    # Idealized cage, in half-widths: x right, y up, z toward viewer.
    # The wings sit below and slightly inward from the bridgeheads. Fit
    # only the seven carbons; the Br direction is held out for selection.
    cage = np.array([[-1, -.6, -.25], [0, 0, 0], [1, -.6, -.25],
                     [-1, -.6, -1.5], [0, 0, -1.75], [1, -.6, -1.5],
                     [0, .8, -.875]])
    design = np.column_stack((cage, np.ones(7)))
    fit = np.linalg.lstsq(design, vertices[:7], rcond=None)[0]
    projected = design @ fit
    if np.linalg.norm(projected-vertices[:7], axis=1).max() > .16*w:
        return ""
    # Check handedness and depth at the interrupted crossing. Image y is down.
    toward = np.cross(fit[:3, 0], -fit[:3, 1])
    crossing = np.column_stack((projected[6]-projected[1], projected[3]-projected[4]))
    if abs(np.linalg.det(crossing)) < .05*w*w:
        return ""
    toward /= np.linalg.norm(toward)
    t, u = np.linalg.solve(crossing, projected[3]-projected[1])
    near = cage[1] + t*(cage[6]-cage[1])
    far = cage[3] + u*(cage[4]-cage[3])
    if not (.1 < t < .9 and .1 < u < .9 and (near-far) @ toward > .5):
        return ""

    # Two tetrahedral sites straddle the plane of the C-C bonds. Their
    # projections must distinguish the observed Br stroke unambiguously.
    a, b = cage[[1, 5]] - cage[2]
    bisector = a/np.linalg.norm(a) + b/np.linalg.norm(b)
    normal = np.cross(a, b)
    sites = (-bisector/np.linalg.norm(bisector)
             + np.array([[1], [-1]]) * np.sqrt(2)*normal/np.linalg.norm(normal))
    rays = sites @ fit[:3]
    if np.linalg.norm(observed) < .1*w or np.linalg.norm(rays, axis=1).min() < .15*w:
        return ""
    cosines = rays @ observed / (np.linalg.norm(rays, axis=1)*np.linalg.norm(observed))
    if not (cosines.max() > .98 and cosines.min() < .5):
        return ""
    conformer = Chem.Conformer(len(vertices))
    for i, pos in enumerate(np.vstack((cage, cage[2]+sites[cosines.argmax()]))):
        conformer.SetAtomPosition(i, pos)
    graph.AddConformer(conformer)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistryFrom3D(graph)
    return Chem.MolToSmiles(graph)
