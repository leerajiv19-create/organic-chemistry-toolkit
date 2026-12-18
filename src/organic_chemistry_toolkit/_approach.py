"""Offline approach geometry. Imposed torsions are never treated as minima."""

from functools import lru_cache

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from .stereochemistry import _chair_pair, _ensemble, _pucker, cip_priority


@lru_cache(maxsize=96)
def _sample(text, mode):
    return _approach(text, mode, n=12)


def _prediction_geometry(mol, candidates):
    """Match sampled approaches to actual input sites, not canonical SMILES indices."""
    evidence = {}
    if candidates.empty or mol.GetNumHeavyAtoms() > 24:
        return evidence
    text = Chem.MolToSmiles(mol, canonical=False)
    order = list(mol.GetPropsAsDict(includePrivate=True, includeComputed=True)["_smilesAtomOutputOrder"])
    for path, row in enumerate(candidates.itertuples(), 1):
        if row.hydride_face in ("Re", "Si"):
            mode = "carbonyl"
        elif row.mechanism == "E2" and row.template == "dehydrohalogenation":
            if not all(row.sites.get(i, (None,))[0] == 0 for i in (1, 2)):
                continue
            beta, alpha = (row.sites[i][1] for i in (1, 2))
            mode = "chair" if mol.GetBondBetweenAtoms(alpha, beta).IsInRing() else "acyclic"
        else:
            continue
        try:
            sample = _sample(text, mode)
        except (ValueError, RuntimeError) as exc:
            evidence[path] = dict(status="unresolved", note=str(exc))
            continue
        if mode == "carbonyl":
            if row.sites.get(2) != (0, order[sample["center"]]):
                continue
            hits = [r for r in sample["measurements"] if r["face"] == row.hydride_face]
            label = f"{row.hydride_face} face at C[{order[sample['center']]}]"
        else:
            hits = [r for r in sample["measurements"] if r["aligned"]
                    and (order[r["alpha"]], order[r["beta"]]) == (alpha, beta)]
            label = f"Anti C[{alpha}]–C[{beta}] ({mode})"
        count = len({r["id"] for r in hits})
        gap = max((r["clearance_A"] for r in hits), default=None)
        note = f"{label}: {count} sampled conformers."
        if gap is not None:
            note += f" Best probe clearance {gap:g} Å; negative means overlap."
        else:
            note += " No alignment sampled; other conformers may exist."
        evidence[path] = dict(status="sampled" if hits else "unresolved", mode=mode,
                              conformers=count, best_clearance_A=gap,
                              note=note + " Geometry alone does not establish preference.")
    return evidence


def _contacts(m, xyz, origin, direction, excluded, radius, stop):
    pt = Chem.GetPeriodicTable()
    atoms = [a for a in m.GetAtoms() if a.GetIdx() not in excluded]
    indices = [a.GetIdx() for a in atoms]
    radii = np.array([pt.GetRvdw(a.GetAtomicNum()) for a in atoms])
    # Nearest point on the approach segment for each substrate atom.
    delta = xyz[indices] - origin
    along = np.clip(delta @ direction, stop, 4.0)
    distances = np.linalg.norm(delta - along[:, None] * direction, axis=1)
    gaps = distances - radii - radius
    j = int(gaps.argmin())
    return dict(nearest=indices[j], distance_A=round(float(distances[j]), 3),
                clearance_A=round(float(gaps[j]), 3), contacts=int(sum(gaps < 0)))


def _e2(m, energies, cyclic, radius):
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[Cl,Br,I]-[CX4]-[CX4]"))
    if cyclic:
        if m.GetRingInfo().NumRings() != 1:
            raise ValueError("Use one isolated cyclohexane ring.")
        sites = [(x, a, b) for x, a, b in sites if m.GetBondBetweenAtoms(a, b).IsInRing()]
        energies = _chair_pair(m, energies, require_pair=False)
    else:
        sites = [(x, a, b) for x, a, b in sites if not m.GetBondBetweenAtoms(a, b).IsInRing()]
    if not sites:
        raise ValueError("Need Cl, Br or I on an sp³ carbon with a matching sp³ beta carbon.")
    rows = []
    for i, _ in energies:
        xyz = m.GetConformer(i).GetPositions()
        positions = {}
        if cyclic:
            positions = {j: (pos, side) for _, j, _, pos, side in _pucker(m, i)[1]}
        for x, a, b in sites:
            hs = [h.GetIdx() for h in m.GetAtomWithIdx(b).GetNeighbors() if h.GetAtomicNum() == 1]
            for h in hs or [None]:
                angle = (rdMolTransforms.GetDihedralDeg(m.GetConformer(i), x, a, b, h)
                         if h is not None else None)
                anti = angle is not None and abs(angle) >= 160
                row = dict(id=i, leaving=x, alpha=a, beta=b, hydrogen=h,
                           torsion_deg=None if angle is None else round(angle, 2), anti=anti)
                if h is not None:
                    row.update(_contacts(m, xyz, xyz[h], _unit(xyz[h] - xyz[b]), (b, h), radius, 2.0))
                if cyclic:
                    pos, side = positions[x]
                    hp, hsense = positions.get(h, ("absent", None))
                    row.update(leaving_position=pos, hydrogen_position=hp,
                               trans_diaxial=pos == hp == "axial" and side != hsense)
                row["aligned"] = anti and row.get("trans_diaxial", True)
                rows.append(row)
    return rows


def _unit(v):
    return v / np.linalg.norm(v)


def _angle(u, v):
    return round(float(np.degrees(np.arccos(np.clip(_unit(u) @ _unit(v), -1, 1)))), 2)


def _faces(m, conf, ids, radius):
    # Ligands 1→2→3 appear counterclockwise when viewed along -normal.
    xyz = conf.GetPositions()
    o, second, third = ids
    c = m.GetAtomWithIdx(o).GetNeighbors()[0].GetIdx()
    normal = _unit(np.cross(xyz[second] - xyz[o], xyz[third] - xyz[o]))
    axis = _unit(xyz[o] - xyz[c])
    normal = _unit(normal - axis * (axis @ normal))
    theta = np.radians(107)
    for name, sign in (("Re", -1), ("Si", 1)):
        direction = np.cos(theta) * axis + sign * np.sin(theta) * normal
        yield direction, dict(face=name, angle_deg=_angle(axis, direction),
                              **_contacts(m, xyz, xyz[c], direction, (c, o), radius, 2.5))


def _models(m, conf, ids, radius):
    # Narrow polar Felkin–Anh case: O=CH–CH(OR)–alkyl.
    sites = m.GetSubstructMatches(Chem.MolFromSmarts(
        "[O]=[CH;!R]-[C@H;!R](-[O;X2;H0;+0]-[CX4])-[CX4]"))
    if len(sites) != 1:
        raise ValueError("Compare models only for O=CH–CH(OR)–alkyl with explicit alpha stereo.")
    o, c, alpha, donor, _, alkyl = sites[0]
    h = next(a.GetIdx() for a in m.GetAtomWithIdx(alpha).GetNeighbors() if a.GetAtomicNum() == 1)
    rows = []
    for target in (-90, 90, 0):
        # SetDihedralDeg needs an owning molecule for bond traversal.
        copy = Chem.Mol(m, False, conf.GetId())
        pose = copy.GetConformer()
        rdMolTransforms.SetDihedralDeg(pose, o, c, alpha, donor, target)
        xyz = pose.GetPositions()
        bond = _unit(xyz[alpha] - xyz[c])

        def projected(v):
            return v - bond * (v @ bond)

        for direction, row in _faces(copy, pose, ids, radius):
            row.update(model="polar Felkin-Anh" if target else "chelation",
                       torsion_deg=round(rdMolTransforms.GetDihedralDeg(pose, o, c, alpha, donor), 2),
                       oxygen_gap_A=round(float(np.linalg.norm(xyz[o] - xyz[donor])), 3))
            for atom, label in ((donor, "OR"), (alkyl, "alkyl"), (h, "H")):
                row[label + "_offset_deg"] = _angle(projected(direction), projected(xyz[atom] - xyz[alpha]))
            row["matches_model"] = (row["OR_offset_deg"] > 150 if target else True) and (
                row["H_offset_deg"] < row["alkyl_offset_deg"])
            rows.append(row)
    return rows


def _approach(smiles, mode="chair", n=32, radius=1.2):
    if mode not in ("chair", "acyclic", "carbonyl", "compare"):
        raise ValueError("Choose chair, acyclic, carbonyl or compare.")
    if type(n) is not int or not 1 <= n <= 128 or not 0.5 <= radius <= 2.5:
        raise ValueError("Request 1–128 conformers and a probe radius of 0.5–2.5 Å.")
    s = smiles.strip()
    mol = Chem.MolFromSmiles(s) if s and not any(ch.isspace() for ch in s) else None
    if not mol or len(Chem.GetMolFrags(mol)) != 1 or mol.GetNumHeavyAtoms() > 40:
        raise ValueError("Enter one substrate SMILES with at most 40 heavy atoms.")
    if any(str(site.specified) != "Specified" for site in Chem.FindPotentialStereo(mol)):
        raise ValueError("Specify all stereochemistry first (@/@@ and double-bond slashes).")
    if any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
           or a.GetAtomicNum() not in (1, 6, 7, 8, 9, 16, 17, 35, 53) for a in mol.GetAtoms()):
        raise ValueError("Use neutral, closed-shell, unmapped organic substrates.")
    m, energies = _ensemble(mol, n)
    report = dict(mode=mode, smiles=s, seed=42, requested=n, converged=len(energies), radius_A=radius,
                  force_field="MMFF94" if AllChem.MMFFHasAllMoleculeParams(m) else "UFF",
                  relative_kcal_mol={i: round(e - energies[0][1], 4) for i, e in energies},
                  notes=["Sampled minima can repeat. Energies are not barriers; no yield or major product inferred.",
                         "More clearance means less crowding on this path only; negative means overlap."])
    if mode in ("chair", "acyclic"):
        rows = _e2(m, energies, mode == "chair", radius)
        if mode == "chair" and len({r["id"] for r in rows}) < 2:
            report["notes"].append("Only one chair sampled; increase the conformer count.")
        report["notes"].append("Aligned requires |X–Cα–Cβ–H| ≥160° and, for chairs, trans diaxial. "
                               "Probe follows Cβ–H extension 4→2 Å from H. Other conformers may exist.")
    else:
        carbonyls = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[O])([#6,#1])[#6,#1]"))
        if len(carbonyls) != 1:
            raise ValueError("Use one aldehyde or ketone.")
        c = carbonyls[0][0]
        ligands = cip_priority(m, c)
        if ligands.priority.nunique() != 3:
            raise ValueError("Re/Si needs three distinguishable carbonyl ligands.")
        ids = list(map(int, ligands.atom))
        report.update(center=c, priority_atoms=ids)
        rows = [dict(id=i, **row) for i, _ in energies for _, row in _faces(m, m.GetConformer(i), ids, radius)]
        report["notes"].append("Legacy CIP; check complex ligands. Probe travels 4→2.5 Å at 107° to C=O.")
        if mode == "compare":
            report["models"] = _models(m, m.GetConformer(energies[0][0]), ids, radius)
            report["notes"].append("Imposed poses from the lowest sampled conformer: polar Felkin-Anh "
                                   "anti to OR near H; chelation assumes syn oxygens and approach away from alkyl. "
                                   "No metal, solvent, binding energy or transition state modeled.")
    report["measurements"] = rows
    return report
