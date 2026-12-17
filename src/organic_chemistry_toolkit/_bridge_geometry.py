"""Independent physical check of the upright bromonorbornane perspective."""

from functools import lru_cache
from itertools import product

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ._bridge_review import _bridge_sketch, _bridge_stereo


@lru_cache(maxsize=1)
def _conformers(graph_bytes):
    """Embed all four configurations independently, in sketch atom order."""
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    models = []
    for head, site in product(tags, repeat=2):
        mol = Chem.Mol(graph_bytes)
        # Opposite ends of the cage have reversed wing neighbor order
        # (0,2,6 vs 5,3,6), so physically linked heads use equal local tags.
        for idx in (1, 4):
            mol.GetAtomWithIdx(idx).SetChiralTag(head)
        mol.GetAtomWithIdx(2).SetChiralTag(site)
        stereo = Chem.MolToSmiles(mol)
        explicit = Chem.AddHs(mol)
        if (AllChem.EmbedMolecule(explicit, randomSeed=1, maxAttempts=40) != 0
                or AllChem.MMFFOptimizeMolecule(explicit, maxIters=300) != 0):
            return ()
        Chem.AssignStereochemistryFrom3D(explicit, replaceExistingTags=True)
        if Chem.MolToSmiles(Chem.RemoveHs(explicit)) != stereo:
            return ()
        xyz = explicit.GetConformer().GetPositions()[:8]
        xyz.setflags(write=False)
        models.append((stereo, xyz))
    return tuple(models)


def _physical_stereo(graph, vertices, observed):
    """Use the observed crossing to select depth, then the held-out Br ray."""
    Chem.SanitizeMol(graph)
    models = _conformers(graph.ToBinary())
    if len({s for s, _ in models}) != 4:
        return ""
    width = np.ptp(vertices[:7, 0]) + 1
    front = vertices[6] - vertices[1]
    rear = vertices[4] - vertices[3]
    crossing = np.column_stack((front, -rear))
    if abs(np.linalg.det(crossing)) < .05*width**2:
        return ""
    t, u = np.linalg.solve(crossing, vertices[3]-vertices[1])
    if not (.1 < t < .9 and .1 < u < .9):
        return ""
    if np.linalg.norm(observed) < .1*width:
        return ""
    visible = []
    for stereo, xyz in models:
        cage = np.column_stack((xyz[:7], np.ones(7)))
        fit = np.linalg.lstsq(cage, vertices[:7], rcond=None)[0]
        projected = cage @ fit
        residual = np.linalg.norm(projected - vertices[:7], axis=1) / width
        if residual.max() > .18 or np.mean(residual**2) > .1**2:
            return ""
        lines = np.column_stack((projected[6]-projected[1], projected[3]-projected[4]))
        if abs(np.linalg.det(lines)) < .05*width**2:
            return ""
        fractions = np.linalg.solve(lines, projected[3]-projected[1])
        if np.max(abs(fractions - [t, u])) > .15 or not np.all((.1 < fractions) & (fractions < .9)):
            return ""
        # Image y increases downward. The continuous bridge must lie closer
        # than the interrupted perimeter at the measured segment fractions.
        toward = np.cross(fit[:3, 0], -fit[:3, 1])
        if np.linalg.norm(toward) < .01*width**2:
            return ""
        near = xyz[1] + t*(xyz[6]-xyz[1])
        far = xyz[3] + u*(xyz[4]-xyz[3])
        depth = (near-far) @ toward / np.linalg.norm(toward)
        if abs(depth) < .5:  # angstroms
            return ""
        if depth > 0:
            ray = (xyz[7]-xyz[2]) @ fit[:3]
            if np.linalg.norm(ray) < .15*width:
                return ""
            cosine = ray @ observed / (np.linalg.norm(ray)*np.linalg.norm(observed))
            visible.append((cosine, stereo))
    visible.sort()
    if len(visible) == 2 and visible[0][0] < .5 and visible[1][0] > .98:
        return visible[1][1]
    return ""


def _confirmed_bridge(image, readings):
    """Require external connectivity, an intact sketch and two stereo models."""
    sketch = _bridge_sketch(image)
    if not sketch or not readings:
        return ""
    graph, vertices, body = sketch
    preview = _bridge_stereo(image)
    if not preview:
        return ""
    # The sketch places the endpoint directly below C2 by construction.
    # Instead measure the slope from all ink in the checked terminal stroke.
    rows, cols = np.nonzero(body[round(vertices[2, 1]+.055*body.shape[1]):])
    if len(rows) < 2 or np.ptp(rows) < .1*body.shape[1]:
        return ""
    centered = rows - rows.mean()
    slope = centered @ cols / (centered @ centered)
    observed = np.array([slope, 1.]) * np.ptp(rows)
    try:
        if _physical_stereo(graph, vertices, observed) != preview:
            return ""
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return ""

    target = Chem.MolFromSmiles(preview)
    connectivity = Chem.MolToSmiles(graph)
    corroborated = False
    for index, text in enumerate(readings):
        if not text:
            continue
        candidate = Chem.MolFromSmiles(text)
        if candidate is None:
            return ""
        plain = Chem.Mol(candidate)
        Chem.RemoveStereochemistry(plain)
        if Chem.MolToSmiles(plain) != connectivity:
            continue
        # Only the native and corrected passes are guaranteed independent
        # of the connectivity and perspective previews appended by the reader.
        corroborated |= index < 2
        if target.HasSubstructMatch(candidate, useChirality=True):
            continue
        # Override only a lone bridgehead tag. A Br-site disagreement or
        # multiple specified centers is not a depth-only ambiguity.
        tagged = [a for a in candidate.GetAtoms() if a.GetChiralTag()]
        if len(tagged) != 1 or any(a.GetAtomicNum() != 6 for a in tagged[0].GetNeighbors()):
            return ""
    return preview if corroborated else ""
