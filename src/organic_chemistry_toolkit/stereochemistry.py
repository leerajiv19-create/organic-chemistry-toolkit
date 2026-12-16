from rdkit.Chem import AllChem
from rdkit import Chem
from itertools import combinations
import numpy as np
import pandas as pd
from .core import _embed_3d, molecule
from .laboratory import _lab_number
from .planning import _syn_key, _syn_size


def _positive(x):
    x = _lab_number(x, "quantity")
    if x <= 0:
        raise ValueError("Expected a positive quantity")
    return x


def cip_priority(name, center):
    """Show direct ligands, atomic numbers, next shell and RDKit legacy CIP order. Complex stereoligands can require additional rules."""
    m = Chem.AddHs(molecule(name))
    Chem.AssignStereochemistry(m, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    rows = []
    for a in m.GetAtomWithIdx(int(center)).GetNeighbors():
        shell = sorted(
            [b.GetAtomicNum() for b in a.GetNeighbors() if b.GetIdx() != center], reverse=True
        )
        rows.append(
            (
                a.GetIdx(),
                a.GetSymbol(),
                a.GetAtomicNum(),
                a.GetIsotope(),
                shell,
                a.GetIntProp("_CIPRank"),
            )
        )
    t = pd.DataFrame(rows, columns=["atom", "symbol", "Z", "isotope", "neighbors_Z", "rank"])
    t["priority"] = t["rank"].rank(method="dense", ascending=False).astype(int)
    return t.sort_values("priority", ignore_index=True)


def assign_rs(name):
    """Return tetrahedral assignments and priority tables; view with ligand 4 away, then follow 1 → 2 → 3."""
    m = molecule(name)
    return {
        i: dict(
            configuration=label,
            ligands=cip_priority(m, i),
            sense={"R": "clockwise", "S": "counterclockwise"}.get(
                label, "unspecified or pseudoasymmetric"
            ),
        )
        for i, label in Chem.FindMolChiralCenters(
            m, includeUnassigned=True, useLegacyImplementation=False
        )
    }


def assign_ez(name):
    """List potential double-bond sites, CIP labels, and the same-side (Z) or opposite-side (E) relationship."""
    m = molecule(name)
    from rdkit.Chem import rdCIPLabeler

    rdCIPLabeler.AssignCIPLabels(m)
    rows = []
    for s in Chem.FindPotentialStereo(m):
        if str(s.type) != "Bond_Double":
            continue
        b = m.GetBondWithIdx(s.centeredOn)
        label = b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else "?"
        ends = (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        high = []
        for i, j in [ends, ends[::-1]]:
            t = cip_priority(m, i)
            high.append(int(t[t.atom != j].iloc[0].atom))
        rows.append(
            (ends, high, label, {"Z": "same side", "E": "opposite sides"}.get(label, "not assigned"))
        )
    return pd.DataFrame(rows, columns=["bond", "high_priority_atoms", "configuration", "relationship"])


def meso_check(name):
    """Compare the tetrahedral mirror with the input. Return None for unresolved stereocenters."""
    m = molecule(name)
    centers = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    if any(l == "?" for i, l in centers):
        return None
    mirror = Chem.Mol(m)
    for i, l in centers:
        mirror.GetAtomWithIdx(i).InvertChirality()
    return len(centers) >= 2 and _syn_key(m) == _syn_key(mirror)


def _ensemble(name, n):
    m = Chem.AddHs(molecule(name))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    ids = AllChem.EmbedMultipleConfs(m, numConfs=_syn_size(n, "n", 1), params=params)
    optimize = (
        AllChem.MMFFOptimizeMoleculeConfs
        if AllChem.MMFFHasAllMoleculeParams(m)
        else AllChem.UFFOptimizeMoleculeConfs
    )
    es = sorted(
        [(i, e) for i, (status, e) in zip(ids, optimize(m, maxIters=500)) if status == 0],
        key=lambda x: x[1],
    )
    if not es:
        raise ValueError("No converged conformers")
    return m, es


def conformer_population(name, n=50, T=298.15, rms=0.4):
    """Boltzmann percentages at T kelvin for converged conformers pruned by heavy-atom aligned RMSD in Å."""
    from rdkit.Chem import rdMolAlign

    m, es = _ensemble(name, n)
    heavy = Chem.RemoveHs(m)
    keep = []
    rms = _positive(rms)
    for i, e in es:
        if all(rdMolAlign.GetBestRMS(heavy, heavy, i, j, maxMatches=1000) >= rms for j, _ in keep):
            keep.append((i, e))
    t = pd.DataFrame(keep, columns=["id", "kcal_mol"])
    t["relative"] = t.kcal_mol - t.kcal_mol.min()
    w = np.exp(-t.relative / (0.00198720426 * _positive(T)))
    t["population_pct"] = 100 * w / w.sum()
    return t


def steric_interactions(name, scale=0.85):
    """List short nonbonded contacts below scale times summed van der Waals radii; omit pairs fewer than three bonds apart."""
    m = _embed_3d(name)
    pt = Chem.GetPeriodicTable()
    d = Chem.GetDistanceMatrix(m)
    xyz = m.GetConformer().GetPositions()
    rows = []
    for i, j in combinations(range(len(xyz)), 2):
        if d[i, j] < 3 or d[i, j] > 1e6:
            continue
        r = sum(pt.GetRvdw(m.GetAtomWithIdx(x).GetAtomicNum()) for x in (i, j))
        dist = np.linalg.norm(xyz[i] - xyz[j])
        if dist < _positive(scale) * r:
            rows.append((i, j, dist, dist / r))
    return pd.DataFrame(rows, columns=["a", "b", "distance_A", "vdw_ratio"]).sort_values("vdw_ratio")


def _pucker(m, i):
    rings = [
        r
        for r in m.GetRingInfo().AtomRings()
        if len(r) == 6
        and all(
            m.GetAtomWithIdx(x).GetAtomicNum() == 6
            and m.GetAtomWithIdx(x).GetHybridization() == Chem.HybridizationType.SP3
            and m.GetRingInfo().NumAtomRings(x) == 1
            for x in r
        )
    ]
    if len(rings) != 1:
        raise ValueError("Requires one isolated saturated six-carbon ring")
    ring = rings[0]
    xyz = m.GetConformer(i).GetPositions()
    pts = xyz[list(ring)]
    pts -= pts.mean(axis=0)
    normal = np.cross(pts, np.roll(pts, -1, axis=0)).sum(axis=0)
    normal /= np.linalg.norm(normal)
    z = pts @ normal
    phase = 1 if z[0] > 0 else -1
    if np.min(z * phase * np.array([1, -1] * 3)) < 0.09:
        return 0, []
    rows = []
    for x in ring:
        for a in m.GetAtomWithIdx(x).GetNeighbors():
            j = a.GetIdx()
            if j in ring:
                continue
            v = xyz[j] - xyz[x]
            projection = v @ normal / np.linalg.norm(v)
            rows.append(
                (
                    x,
                    j,
                    a.GetSymbol(),
                    "axial" if abs(projection) > 0.75 else "equatorial",
                    "up" if projection > 0 else "down",
                )
            )
    return phase, rows


def _chair_pair(m, es, require_pair=True):
    first = None
    for i, e in sorted(es, key=lambda x: x[1]):
        phase, rows = _pucker(m, i)
        if not phase:
            continue
        faces = {(x, j): side for x, j, s, pos, side in rows if s != "H"}
        if first is None:
            first = (i, e, phase, faces)
        elif phase == -first[2] and faces == first[3]:
            return [first[:2], (i, e)]
    if first is not None and not require_pair:
        return [first[:2]]
    raise ValueError("No opposite chair pair sampled; increase n or specify stereochemistry.")


def chair_analysis(name, n=100, *, require_pair=True):
    """Compare sampled opposite chairs. Disable require_pair to inspect a lone sampled chair, without a flip energy."""
    m, es = _ensemble(name, n)
    pair = _chair_pair(m, es, require_pair)
    if len(pair) == 1:
        print("Only one chair sampled. Its relative zero is a reference, not a measured flip energy.")
    return pd.DataFrame(
        [(i, e - pair[0][1], *row) for i, e in pair for row in _pucker(m, i)[1]],
        columns=["id", "relative_kcal_mol", "ring_atom", "substituent", "element", "position", "face"],
    )


def axial_equatorial(name, n=50):
    """Classify substituents in the lowest sampled chair. Up/down uses the ring traversal as reference."""
    m, es = _ensemble(name, n)
    for i, e in es:
        phase, rows = _pucker(m, i)
        if phase:
            return pd.DataFrame(
                rows, columns=["ring_atom", "substituent", "element", "position", "face"]
            )
    raise ValueError("No chair sampled")
