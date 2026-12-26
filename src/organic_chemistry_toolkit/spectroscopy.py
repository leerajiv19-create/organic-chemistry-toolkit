from collections import Counter
from itertools import product

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

from ._plots import _show, _subplots
from ._spin_lab import _diastereotopic_sites, _distinct_methylene_h
from .core import _chemical_copy, _group_patterns, molecule
from .laboratory import ir_compare
from .planning import _syn_size

_shift_rules = [
    ("ester formyl", "[CH](=O)O[#6]", (7.8, 8.6), (155, 164)),
    ("carboxyl derivative", "[C](=O)[O,N]", (8, 8.6), (155, 185)),
    ("aldehyde", "[CH,CH2]=O", (9, 10.5), (190, 205)),
    ("imine", "[CX3;!$(C-[!#6])]=[NX2;+0]-[#6]", (7, 9), (145, 180)),
    ("thioester", "[CX3](=O)S[#6]", None, (185, 205)),
    ("conjugated ketone", "[C](=O)([#6])C=C", None, (185, 205)),
    ("ketone", "[C]=O", None, (195, 220)),
    ("aryl C–O", "c[OX2]", None, (140, 165)),
    ("aromatic", "[cH]1[nH]ccc1", (6.2, 7.4), (110, 135)),
    ("aromatic", "[cH]1c[nH]cc1", (5.7, 6.7), (100, 125)),
    ("aromatic", "c", (6.4, 8.6), (105, 160)),
    ("vinyl", "[CH,CH2]=C[OH]", (4.0, 6.8), (85, 125)),
    ("vinyl", "C=C", (4.5, 6.8), (100, 155)),
    ("alkynyl", "C#C", (1.8, 3.2), (65, 95)),
    ("nitrile", "C#N", None, (110, 125)),
    ("epoxide carbon", "[CX4;r3]1OC1", (2.2, 3.5), (35, 65)),
    ("hemiacetal carbon", _group_patterns["Hemiacetal"], (4.2, 6.0), (85, 110)),
    ("acetal carbon", _group_patterns["Acetal"], (4.2, 6.0), (90, 115)),
    ("ester methoxy", "[CH3]OC=O", (3.5, 4.1), (49, 55)),
    ("cyclic ether methylene", "[CX4H2;r5]@[O;r5]@[CX4]", (3.2, 4.5), (55, 85)),
    ("ether methine", "[CX4H1]O[CX4]", (3.4, 4.2), (60, 90)),
    ("ether methylene", "[CX4H2]O[CX4]", (3.2, 3.8), (55, 80)),
    ("C–O", "[CX4]O", (3.2, 4.5), (50, 90)),
    ("nitroalkane", "[CX4][N+](=O)[O-]", (4.0, 5.2), (60, 95)),
    ("arylamine methylene", "[CH2][NX3;!$(NC=O)]c", (2.8, 4.0), (35, 65)),
    ("C–N", "[CX4]N", (2.1, 3.6), (25, 65)),
    ("trichloromethyl H", "[CX4H1](Cl)(Cl)Cl", (7.0, 7.6), (74, 82)),
    ("dichloromethane", "[CX4H2](Cl)Cl", (5.0, 5.6), (50, 57)),
    ("gem-dichloride", "[CX4H1](Cl)Cl", (5.2, 6.5), (60, 90)),
    ("alpha nitrile", "[CX4]C#N", (1.9, 2.8), (0, 40)),
    ("alpha sulfoxide", "[CX4][SX3](=O)[#6]", (2.3, 3.3), (30, 65)),
    ("alkyl fluoride", "[CX4H2]F", (4.1, 4.8), (70, 95)),
    ("alkyl bromide", "[CX4H2]Br", (3.1, 3.7), (20, 45)),
    ("C–halogen", "[CX4][Cl,Br,F,I]", (2.5, 4.8), (10, 95)),
    ("acyl methyl", "[CH3]C=O", (1.9, 2.7), (15, 35)),
    ("allylic thioester methylene", "[CH2]([SX2]C=O)C=C", (3.0, 4.0), (20, 45)),
    ("allylic methylene", "[CH2]C=C", (1.6, 3.1), (15, 45)),
    ("alpha carbonyl", "[CX4]C=O", (1.9, 2.7), (15, 55)),
    ("benzylic / allylic", "[CX4][$([c]),$(C=C)]", (1.6, 3.1), (15, 50)),
    ("alkyl", "[CX4]", (0.7, 1.9), (5, 55)),
    ("acid OH", "[OH]C=O", (10, 13), None),
    ("enol OH", "[OH]C=C", (4, 16), None),
    ("OH", "[OH]", (0.5, 7), None),
    ("NH", "[nH]", (7, 13), None),
    ("NH", "[NH,NH2,NH3]", (0.5, 10), None),
    ("SH", "[SH]", (1, 4), None),
]


# Refine only the indicated parent rule. In particular, an acetal or
# epoxide must not inherit the estimate for an ordinary ether. The last
# number is an illustrative position, not necessarily the range midpoint.
_proton_rules = [
    ("NH", "[N+;X4;!$([N+]-[!#6])]", "ammonium NH", (4, 12), 8.0),
    ("NH", "[NX3;+0]C(=O)N", "urea NH", (4, 10), 6.5),
    ("NH", "[NX3;+0]C(=O)O", "carbamate NH", (4, 9), 5.5),
    ("NH", "[NX3;+0](C=O)C=O", "imide NH", (7, 13), 10.0),
    ("NH", "[NX3;+0](C=O)c", "anilide NH", (6, 11), 8.0),
    ("NH", "[NX3;+0]C=O", "amide NH", (4, 10), 6.5),
    ("NH", "[NX3;+0]S(=O)=O", "sulfonamide NH", (4, 11), 7.0),
    # Restrict the free-aniline estimate to an isolated phenyl ring with
    # only H or alkyl substituents. Heteroaryl and electron-poor amines
    # need additional electronic and solvent context.
    ("NH", "[NX3;+0;H2]c1" + "[cH,$([c;R1]-[CX4])]" * 5 + "1",
     "aromatic amine NH", (2, 6), 3.7),
    ("NH", "[NX3;+0;$([NH2][CX4]),$([NH]([CX4])[CX4])]", "NH", (0.5, 5), 2.0),
    ("OH", "[OH;+0]c", "phenol OH", (4, 12), 6.0),
    ("benzylic / allylic", "[CH3]c", "aryl methyl", (2, 2.7), 2.35),
    ("benzylic / allylic", "[CH3]C=C", "allylic methyl", (1.5, 2.2), 1.8),
    ("benzylic / allylic", "[CH2](c)[CX4]", "benzylic methylene", (2.2, 3.3), 2.7),
    ("acyl methyl", "[CH3]C(=O)[O,N]", "acetyl methyl", (1.7, 2.4), 2.05),
    ("acyl methyl", "[CH3]C(=O)c", "aryl ketone methyl", (2.3, 2.9), 2.55),
    ("acyl methyl", "[CH3]C(=O)[CX4]", "alkyl ketone methyl", (1.9, 2.5), 2.15),
    ("C–O", "[CH3]O[CX4]", "ether methoxy", (3.1, 3.7), 3.35),
    ("C–O", "[CH3][OH]", "alcohol methyl", (3.2, 3.9), 3.5),
    ("C–O", "[CH2]([CX4])OC=O", "ester OCH₂", (3.8, 4.6), 4.15),
    ("C–O", "[CH2]([CX4])[OH]", "primary alcohol CH₂", (3.3, 4.1), 3.65),
    ("C–O", "[CH]([CX4])([CX4])[OH]", "secondary alcohol CH", (3.3, 4.5), 3.9),
    ("C–O", "[CH2](c)OC=O", "benzyl ester OCH₂", (4.8, 5.6), 5.15),
    ("C–O", "[CH2](c)O", "benzylic OCH₂", (4.2, 5.1), 4.6),
    ("ether methylene", "[CH2](c)O", "benzylic OCH₂", (4.2, 5.1), 4.6),
    ("C–N", "[CH3][NX3;+0]C=O", "amide N-methyl", (2.6, 3.5), 3.0),
    ("C–N", "[CH2]([CX4])[NX3;+0;!R]([CX4])[CX4]", "tertiary amine CH₂", (2.1, 3.2), 2.6),
    ("alkyl", "[CH3][CH2][NX3;+0;!$(N-[!#6]);!$(N-[c,CX3,CX2])]", "N-ethyl methyl", (0.8, 1.5), 1.1),
    ("alkyl", "[CH3][CX4;!$(C-[!#6])]", "alkyl methyl", (0.7, 1.5), 1.0),
]
_proton_patterns = [(parent, Chem.MolFromSmarts(pattern), label, window, ppm)
                    for parent, pattern, label, window, ppm in _proton_rules]


def _proton_estimates(m, env):
    estimates = {}
    for parent, pattern, label, window, ppm in _proton_patterns:
        for i, *_ in m.GetSubstructMatches(pattern, uniquify=False):
            if env.get(i, (None,))[0] == parent:
                estimates.setdefault(i, (label, window, ppm))
    return estimates


def _acetal_ranks(m):
    """Include mirror symmetry in an achiral medium, retaining local stereo."""
    pattern = Chem.MolFromSmarts("[CH]1(O[CH]([CH3])C(=O)[CH]([CH3])O1)[#6]")
    hits = m.GetSubstructMatches(pattern)
    if len(hits) != 1 or not all(m.GetAtomWithIdx(hits[0][i]).GetChiralTag() for i in (2, 6)):
        return None
    # The acetal H and substituent cannot exchange. Pin their orientation
    # even if the two paths appear equivalent to the graph ranker.
    probe = Chem.Mol(m)
    center = probe.GetAtomWithIdx(hits[0][0])
    if not center.GetChiralTag():
        center.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return _achiral_ranks(probe)


def _achiral_ranks(probe):
    """Only a whole-molecule reflection, never a single-center inversion."""
    mirror = Chem.Mol(probe)
    for atom in mirror.GetAtoms():
        atom.InvertChirality()
    ranks = list(range(probe.GetNumAtoms()))
    for query in (probe, mirror):
        maps = probe.GetSubstructMatches(query, uniquify=False, useChirality=True, maxMatches=513)
        if len(maps) > 512:
            return None
        for mapping in maps:
            for i, j in enumerate(mapping):
                ranks[i] = min(ranks[i], j)
    return ranks


def _simple_ring(m):
    """One saturated carbocycle, monosubstituted or two defined ring methines."""
    rings = m.GetRingInfo().AtomRings()
    if len(rings) != 1 or not 4 <= len(rings[0]) <= 7 or len(Chem.GetMolFrags(m)) != 1:
        return ()
    atoms = [m.GetAtomWithIdx(i) for i in rings[0]]
    if any(a.GetAtomicNum() != 6 or a.GetHybridization() != Chem.HybridizationType.SP3
           or a.GetTotalNumHs() not in (1, 2) or a.GetIsotope() or a.GetFormalCharge()
           or a.GetNumRadicalElectrons() for a in atoms):
        return ()
    substituted = [a for a in atoms if a.GetTotalNumHs() == 1]
    if len(substituted) == 1 or (len(substituted) == 2 and all(a.GetChiralTag() for a in substituted)):
        return rings[0]
    return ()


def _signal_ranks(m):
    """Merge equivalent sites exchanged by symmetry-related enolate resonance contributors."""
    ring = _simple_ring(m)
    spatial = _achiral_ranks(m) if ring and any(m.GetAtomWithIdx(i).GetChiralTag() for i in ring) else None
    ranks = spatial or _acetal_ranks(m) or list(Chem.CanonicalRankAtoms(m, breakTies=False))
    if not m.HasSubstructMatch(Chem.MolFromSmarts("[O-]C=CC=O")):
        return ranks
    # Only graph-isomorphic contributors induce permutations of equivalent
    # sites. This preserves isotope, substituent and stereochemical distinctions.
    reference = Chem.MolToSmiles(m)
    classes = {rank: rank for rank in ranks}
    for form in Chem.ResonanceMolSupplier(m, maxStructs=32):
        if Chem.MolToSmiles(form) != reference:
            continue
        for first, second in zip(ranks, Chem.CanonicalRankAtoms(form, breakTies=False)):
            left, right = classes[first], classes[second]
            if left != right:
                classes = {r: left if group == right else group for r, group in classes.items()}
    return [classes[r] for r in ranks]


def _fixed_faces(m, ranks):
    """Groups related by a graph swap but on distinct faces in a rigid unit."""
    arms, paired_h = set(), set()
    ring = set()
    # A graph swap across an exocyclic pair need not exchange the groups
    # in space. Follow each entire arm, preserving symmetry *within* it.
    chiral = None
    for atom in m.GetAtoms():
        if (atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() < 3
                or atom.GetFormalCharge() or atom.GetNumRadicalElectrons()):
            continue
        center = atom.GetIdx()
        neighbors = [n.GetIdx() for n in atom.GetNeighbors()]
        classes = Counter(ranks[i] for i in neighbors)
        twins = [i for i in neighbors if classes[ranks[i]] == 2]
        if len(twins) != 2 or m.GetAtomWithIdx(twins[0]).GetAtomicNum() != 6:
            continue
        rest = [i for i in neighbors if i not in twins]
        other = m.GetAtomWithIdx(rest[0])
        if atom.GetHybridization() == Chem.HybridizationType.SP2:
            if (other.GetAtomicNum() != 6 or
                    m.GetBondBetweenAtoms(center, rest[0]).GetBondType() != Chem.BondType.DOUBLE):
                continue
            ends = [ranks[n.GetIdx()] for n in other.GetNeighbors() if n.GetIdx() != center]
            ends.extend([-1] * other.GetTotalNumHs())
            if len(ends) != 2 or ends[0] == ends[1]:
                continue
        elif atom.GetHybridization() == Chem.HybridizationType.SP3:
            # Labeling one of two identical CH2 arms can create *two*
            # stereocenters, even when the parent is achiral.
            if all(m.GetAtomWithIdx(i).GetTotalNumHs() == 2 and not m.GetAtomWithIdx(i).IsInRing()
                   and m.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP3 for i in twins):
                paired_h.update(twins)
            if chiral is None:
                mirror = Chem.Mol(m)
                for site in mirror.GetAtoms():
                    site.InvertChirality()
                chiral = len(Chem.GetMolFrags(m)) == 1 and Chem.MolToSmiles(mirror) != Chem.MolToSmiles(m)
            if not chiral:
                continue
        else:
            continue
        pieces = []
        for start in twins:
            part, queue = set(), [start]
            while queue:
                i = queue.pop()
                if i == center or i in part:
                    continue
                part.add(i)
                queue.extend(n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors())
            pieces.append(part)
        left, right = pieces
        if Counter(ranks[i] for i in left) == Counter(ranks[i] for i in right):
            arms.update(left | right)
    # Symmetry may repeat the same pair at both ends of a diene. Check
    # class coverage after visiting every center, not one end at a time.
    outside = {rank for i, rank in enumerate(ranks) if i not in arms}
    arms = {i for i in arms if ranks[i] not in outside}
    for triad in m.GetRingInfo().AtomRings():
        if len(triad) != 3:
            continue
        atoms = [m.GetAtomWithIdx(j) for j in triad]
        if (all(a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3
                and a.GetFormalCharge() == 0 and not a.GetNumRadicalElectrons() for a in atoms)
                and sorted(a.GetTotalNumHs() for a in atoms) == [1, 2, 2]):
            ring.update(triad)
    return arms, ring, paired_h


def _proton_faces(m, ranks):
    split = set(_diastereotopic_sites(m))
    for i, other in m.GetSubstructMatches(Chem.MolFromSmarts("[CH2]=[CX3]")):
        end = m.GetAtomWithIdx(other)
        groups = [ranks[n.GetIdx()] for n in end.GetNeighbors() if n.GetIdx() != i]
        groups.extend([-1] * end.GetTotalNumHs())
        if len(set(groups)) == 2:
            split.add(i)
    ring = _simple_ring(m)
    methylenes = [i for i in ring if m.GetAtomWithIdx(i).GetTotalNumHs() == 2]
    if len(methylenes) == len(ring) - 1:
        # A single substituent fixes cis/trans even if its carbon is not stereogenic.
        split.update(methylenes)
    else:
        split.update(i for i in methylenes if _distinct_methylene_h(m, i))
    return split


def _proton_count(atom):
    """Include explicit protium, but not attached deuterium or tritium."""
    return atom.GetTotalNumHs() + sum(
        n.GetAtomicNum() == 1 and n.GetIsotope() in (0, 1) for n in atom.GetNeighbors()
    )


def _signals(name, protons, equal_j=False):
    from ._aromatic_nmr import _aryl_shifts

    m = _chemical_copy(name)
    aryl = _aryl_shifts(m) if protons and any(a.GetIsAromatic() for a in m.GetAtoms()) else {}
    ranks = _signal_ranks(m)
    arms, ring, paired_h = _fixed_faces(m, ranks)
    if protons:
        ring.update(_proton_faces(m, ranks))
    env = {}
    for label, p, h, c in _shift_rules:
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(p), uniquify=False):
            env.setdefault(match[0], (label, h if protons else c))
    estimates = _proton_estimates(m, env) if protons else {}
    rows = []
    for rank in sorted(set(ranks)):
        ids = tuple(i for i, r in enumerate(ranks) if r == rank)
        i = ids[0]
        a = m.GetAtomWithIdx(i)
        nh = _proton_count(a)
        if (protons and not nh) or (not protons and a.GetAtomicNum() != 6):
            continue
        label, window = env.get(i, ("unmodelled", None))
        if len(ids) > 1 and any(env.get(j) != env.get(i) for j in ids):
            # A localized resonance drawing must not select one contributor's
            # chemical shift for a delocalized, symmetry-equivalent environment.
            ranges = [env[j][1] for j in ids if j in env and env[j][1]]
            label = "resonance equivalent"
            window = (min(lo for lo, _ in ranges), max(hi for _, hi in ranges)) if ranges else None
        multiplicity = "exchange"
        if a.GetAtomicNum() == 6:
            neighbors = [
                b
                for b in a.GetNeighbors()
                if b.GetAtomicNum() == 6 and ranks[b.GetIdx()] != rank and _proton_count(b)
            ]
            n = sum(_proton_count(b) for b in neighbors)
            # One symmetry class of ring H (e.g. benzene) cannot split itself.
            aromatic_partners = label == "aromatic" and any(
                ranks[j] != rank and _proton_count(m.GetAtomWithIdx(j))
                for ring in m.GetRingInfo().AtomRings() if i in ring for j in ring
                if m.GetAtomWithIdx(j).GetIsAromatic()
            )
            combine = (equal_j and a.GetHybridization() == Chem.HybridizationType.SP3
                       and all(b.GetHybridization() == Chem.HybridizationType.SP3 for b in neighbors))
            multiplicity = (
                "m"
                if (not combine and len({ranks[b.GetIdx()] for b in neighbors}) > 1)
                or label == "vinyl" or aromatic_partners
                else ["s", "d", "t", "q", "quint", "sext", "sept", "oct"][n] if n < 8 else "m"
            )
            # A single distinct vicinal vinyl H gives a first-order doublet.
            # Keep terminal CH2 and unresolved allylic methylenes as multiplets.
            if label == "vinyl" and nh == 1 and n == 0 and any(
                    b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetTotalNumHs() == 0
                    for b in a.GetBonds()):
                multiplicity = "s"
            elif (label == "vinyl" and nh == n == 1
                    and m.GetBondBetweenAtoms(i, neighbors[0].GetIdx()).GetBondType() == Chem.BondType.DOUBLE):
                multiplicity = "d"
            elif (label == "vinyl" and nh == 1 and len(neighbors) == 1 and n == 3
                  and any(b.GetBondType() == Chem.BondType.DOUBLE
                          and ranks[b.GetOtherAtomIdx(i)] == rank for b in a.GetBonds())):
                # Symmetry-related vinyl protons do not split each other in this
                # first-order estimate. Ignore unresolved long-range coupling.
                multiplicity = "q"
            elif label == "vinyl" and nh == 1 and len(neighbors) == 2 and not a.IsInRing():
                # First-order approximation: one distinct H across C=C and a
                # separate vicinal coupling to an sp3 methine or methyl.
                alkene, alkyl = sorted(neighbors, key=lambda b: b.GetHybridization() == Chem.HybridizationType.SP3)
                if (m.GetBondBetweenAtoms(i, alkene.GetIdx()).GetBondType() == Chem.BondType.DOUBLE
                        and alkene.GetTotalNumHs() == 1
                        and alkyl.GetHybridization() == Chem.HybridizationType.SP3):
                    multiplicity = {1: "dd", 3: "dq"}.get(alkyl.GetTotalNumHs(), "m")
            if label == "vinyl" and nh == 2 and any(
                    b.GetTotalNumHs() == 2 and ranks[b.GetIdx()] == rank for b in a.GetNeighbors()):
                multiplicity = "s"
        ppm = np.mean(window) if window else np.nan
        if i in estimates and label != "resonance equivalent" and all(
                estimates.get(j) == estimates[i] for j in ids):
            label, window, ppm = estimates[i]
        if label == "aromatic" and i in aryl:
            ppm = aryl[i]
            window = min(window[0], ppm), max(window[1], ppm)
        # Neither arbitrary SMILES atom order nor a midpoint assigns a face.
        # Keep the possible atoms on both rows; partition integrals, not shifts.
        if protons and (i in ring or i in paired_h or any(n.GetIdx() in paired_h for n in a.GetNeighbors())):
            multiplicity = "m"
        if i in arms or (protons and (i in ring or i in paired_h) and nh == 2):
            count = (nh if protons else 1) * len(ids) // 2
            for face in ("A", "B"):
                rows.append([ids, f"{label} · face {face}", window, ppm, count,
                             multiplicity if protons else nh])
            continue
        rows.append(
            [
                ids,
                label,
                window,
                ppm,
                nh * len(ids) if protons else len(ids),
                multiplicity if protons else nh,
            ]
        )
    return pd.DataFrame(
        rows,
        columns=[
            "atoms",
            "environment",
            "ppm_range",
            "ppm",
            "H" if protons else "C",
            "splitting" if protons else "attached_H",
        ],
    ).sort_values("ppm", ascending=False, ignore_index=True)


def _condition_protons(mol, table, solvent, shift_model, *, split_pairs=False):
    from ._shift_v2 import _refine_v2, _solvent, _SOLVENTS

    medium = _solvent(solvent) if isinstance(solvent, str) else ""
    if not isinstance(solvent, str) or (solvent.strip() and not medium):
        raise ValueError("Use one NMR solvent: " + ", ".join(_SOLVENTS))
    if shift_model:
        # Retain the original groups for atom-indexed couplings and ring simulation.
        table = _refine_v2(mol, table, shift_model, medium, split_pairs=split_pairs)
    if "method" not in table:
        table = table.assign(method="rule", support=0)
    table["solvent"] = medium
    table["exchange_risk"] = False
    # Illustrative neutral-solute shifts, not universal solvent offsets.
    # DMSO accepts H bonds; an ortho carbonyl can instead bind a phenol internally.
    centers = {
        "CDCl3": {"amide NH": 6.0, "anilide NH": 7.7},
        "DMSO-d6": {"phenol OH": 9.5, "amide NH": 7.8, "anilide NH": 9.9,
                    "alcohol OH": 4.7, "aromatic amine NH": 5.0, "acid OH": 12.3},
    }.get(medium, {})
    ortho = {hit[0] for hit in mol.GetSubstructMatches(Chem.MolFromSmarts("[OH]ccC=O"))}
    alcohol = {hit[0] for hit in mol.GetSubstructMatches(Chem.MolFromSmarts("[OH;+0][CX4]"))}
    for row in table.itertuples():
        if row.splitting != "exchange":
            continue
        if medium in ("D2O", "CD3OD"):
            table.at[row.Index, "exchange_risk"] = True
            continue
        if row.method != "rule":
            continue
        group = row.environment
        if group == "OH" and alcohol.issuperset(row.atoms):
            group = "alcohol OH"
        if group in centers:
            if group == "phenol OH" and not ortho.isdisjoint(row.atoms):
                continue
            table.loc[row.Index, ["ppm", "method", "support"]] = [centers[group], "rule + " + medium, 0]
    return table.sort_values("ppm", ascending=False, ignore_index=True)


def predict_h_nmr(name, *, equal_j=False, couplings=None, solvent="", shift_model=""):
    """Estimate proton shifts and splitting. Supported benzene rings use additive
    substituent effects. Other sites use local group estimates or range
    midpoints. NH and OH positions depend strongly on sample conditions.
    Use solvent="DMSO-d6" or "CDCl3" for selected NH/OH estimates.
    D2O and CD3OD flag possible exchange loss but retain structural H counts.
    Pass a local V2 JSON path as shift_model for supported group centers;
    ppm_range remains the rule range. Supply resolved (atom, atom, J Hz)
    triples for adjacent H-bearing sites, indexed from zero. These replace
    splitting at the listed sites only; include every resolved partner.
    Use equal_j instead for matching saturated vicinal J values.
    Face A/B rows share possible atom indices, not resolved shift assignments.
    """
    mol = _chemical_copy(name)
    table = _signals(mol, True, equal_j)
    if solvent != "" or shift_model:
        table = _condition_protons(mol, table, solvent, shift_model)
    if couplings is None:
        return table
    if equal_j or not isinstance(couplings, (list, tuple)) or not couplings:
        raise ValueError("Supply a nonempty list of coupling triples without equal_j.")
    sites = {i: row.Index for row in table.itertuples() for i in row.atoms}
    ambiguous = {i for row in table.itertuples() if " · face " in row.environment for i in row.atoms}
    resolved = {i: Counter() for i in sites}
    seen = set()
    for triple in couplings:
        if not isinstance(triple, (tuple, list)) or len(triple) != 3:
            raise ValueError("Use (atom, atom, J Hz) triples.")
        a, b, j = triple
        if any(type(i) == int and i in ambiguous for i in (a, b)):
            raise ValueError("Atom indices alone cannot assign face-specific couplings.")
        if (any(type(i) != int or i not in sites for i in (a, b)) or sites[a] == sites[b]
                or not mol.GetBondBetweenAtoms(a, b) or frozenset((a, b)) in seen):
            raise ValueError("Use distinct adjacent proton-bearing environments once per atom pair.")
        if type(j) not in (int, float) or not np.isfinite(j) or j <= 0:
            raise ValueError("Use positive finite coupling constants in Hz.")
        seen.add(frozenset((a, b)))
        for i, partner in ((a, b), (b, a)):
            resolved[i][j] += _proton_count(mol.GetAtomWithIdx(partner))
    table["resolved_J_Hz"] = [()] * len(table)
    for row in table.itertuples():
        patterns = {tuple(sorted(resolved[i].items(), reverse=True)) for i in row.atoms}
        if len(patterns) != 1:
            raise ValueError("Specify consistent couplings for every equivalent site.")
        pattern = patterns.pop()
        if pattern:
            labels = ("s", "d", "t", "q", "quint", "sext", "sept", "oct")
            table.at[row.Index, "splitting"] = "".join(labels[n] if n < 8 else "m" for _, n in pattern)
            table.at[row.Index, "resolved_J_Hz"] = pattern
    return table


def predict_c_nmr(name):
    """Estimate carbon ranges and attached H counts. Midpoints are drawing coordinates, not fitted predictions."""
    return _signals(name, False)


def dept_spectrum(name, angle=135, *, show=True):
    """Return ideal DEPT phases for 45, 90 or 135 degrees and optionally plot a stick diagram."""
    if angle not in (45, 90, 135):
        raise ValueError("Choose 45, 90 or 135")
    t = predict_c_nmr(name)
    t["phase"] = [
        {45: [0, 1, 1, 1, 0], 90: [0, 1, 0, 0, 0], 135: [0, 1, -1, 1, 0]}[angle][n] for n in t.attached_H
    ]
    if show:
        fig, ax = _subplots(figsize=(8, 2.6))
        ax.axhline(0, color="grey", lw=0.7)
        ax.vlines(t.ppm, 0, t.phase, color="#007d76", lw=2)
        ax.set(xlim=(225, 0), ylim=(-1.2, 1.2), xlabel="13C / ppm", title=f"DEPT-{angle} · ideal phases")
        _show(fig)
    return t


def _correlations(name, mode, show):
    h = predict_h_nmr(name)
    y = h if mode == "COSY" else predict_c_nmr(name)
    dist = Chem.GetDistanceMatrix(molecule(name))
    offsets = {"COSY": {1}, "HSQC": {0}, "HMBC": {1, 2}}[mode]
    rows = []
    for i, a in h.iterrows():
        for j, b in y.iterrows():
            if mode == "COSY" and (i == j or "exchange" in (a.splitting, b.splitting)):
                continue
            links = sorted({int(dist[u, v]) for u in a.atoms for v in b.atoms} & offsets)
            if links:
                rows.append(
                    [
                        a.atoms,
                        b.atoms,
                        a.ppm,
                        b.ppm,
                        tuple(n + (2 if mode == "COSY" else 1) for n in links),
                    ]
                )
    t = pd.DataFrame(rows, columns=["H_sites", "partner_sites", "x", "y", "bonds"])
    if show:
        fig, ax = _subplots(figsize=(6, 4))
        ax.scatter(t.x, t.y, marker="x", color="#007d76")
        ax.set(
            xlim=(13, 0),
            ylim=(13 if mode == "COSY" else 225, 0),
            xlabel="1H / ppm",
            ylabel=("1H" if mode == "COSY" else "13C") + " / ppm",
            title=mode + " · possible correlations",
        )
        _show(fig)
    return t


def cosy(name, *, show=True):
    """Show three-bond H–H paths between distinct, nonexchangeable graph environments."""
    return _correlations(name, "COSY", show)


def hsqc(name, *, show=True):
    """Show direct H–C links with approximate chemical shifts."""
    return _correlations(name, "HSQC", show)


def hmbc(name, *, show=True):
    """Show candidate two- and three-bond H–C correlations."""
    return _correlations(name, "HMBC", show)


def isotope_pattern(name, max_shift=8, *, show=True):
    """Convolve natural isotope abundances by nominal mass, including H and fixed labels. Keep bins through lightest + max_shift."""
    table = Chem.GetPeriodicTable()
    limit = _syn_size(max_shift, "max_shift", 0)
    p = np.array([1.0])
    base = 0
    for a in Chem.AddHs(molecule(name)).GetAtoms():
        z = a.GetAtomicNum()
        if a.GetIsotope():
            base += a.GetIsotope()
            continue
        vals = {
            i: table.GetAbundanceForIsotope(z, i) / 100
            for i in range(1, 301)
            if table.GetAbundanceForIsotope(z, i)
        }
        if not vals:
            raise ValueError("No natural abundance data for " + a.GetSymbol())
        lo = min(vals)
        base += lo
        p = np.convolve(p, [vals.get(i, 0) for i in range(lo, max(vals) + 1)])[: limit + 1]
    if not p.max():
        raise ValueError("Increase max_shift")
    t = pd.DataFrame(
        {"nominal_mass": base + np.arange(len(p)), "probability": p, "relative": 100 * p / p.max()}
    )
    if show:
        fig, ax = _subplots(figsize=(7, 2.5))
        ax.vlines(t.nominal_mass, 0, t.relative, color="#007d76", lw=3)
        ax.set(xlabel="Nominal mass / Da", ylabel="Relative intensity")
        _show(fig)
    return t


def formula_from_mass(mass, ppm=5, limits=None):
    """Enumerate neutral, closed-shell CHNO(S, halogen) formulae within ppm; limits map symbols to maximum counts."""
    from .stereochemistry import _positive

    mass = _positive(mass)
    tol = mass * _positive(ppm) / 1e6
    limits = {"C": 40, "H": 82, "N": 6, "O": 12} if limits is None else dict(limits)
    if set(limits) - set("C H N O S F Cl Br I".split()) or "H" not in limits:
        raise ValueError("Include H; supported: C H N O S F Cl Br I")
    pt = Chem.GetPeriodicTable()
    weights = {x: pt.GetMostCommonIsotopeMass(pt.GetAtomicNumber(x)) for x in limits}
    order = sorted(set(limits) - {"H"})
    maxima = {x: min(_syn_size(v, x, 0), int((mass + tol) / weights[x])) for x, v in limits.items()}
    import math

    if math.prod(v + 1 for v in maxima.values()) > 50000000:
        raise ValueError("Narrow element limits")
    rows = []
    for counts in product(*(range(maxima[x] + 1) for x in order)):
        f = Counter(dict(zip(order, counts)))
        subtotal = sum(f[x] * weights[x] for x in order)
        for h in range(
            max(0, math.ceil((mass - tol - subtotal) / weights["H"])),
            min(maxima["H"], int((mass + tol - subtotal) / weights["H"])) + 1,
        ):
            f["H"] = h
            dbe = 1 + f["C"] + (f["N"] - h - sum(f[x] for x in ("F", "Cl", "Br", "I"))) / 2
            if dbe < 0 or not dbe.is_integer():
                continue
            exact = subtotal + h * weights["H"]
            formula = "".join(
                x + (str(f[x]) if f[x] > 1 else "")
                for x in ["C", "H"] + sorted(set(order) - {"C"})
                if f[x]
            )
            rows.append((formula, exact, 1e6 * (exact - mass) / mass, dbe))
    return pd.DataFrame(rows, columns=["formula", "mass", "error_ppm", "DBE"]).sort_values(
        "error_ppm", key=abs, ignore_index=True
    )


def spectral_consistency(name, *, mass=None, h_ppm=None, c_ppm=None, ir=None):
    """Compare supplied neutral exact mass, shift lists and IR bands with one structure; overlaps are not unique assignments."""
    from .stereochemistry import _positive

    out = {}
    if mass is not None:
        expected = Descriptors.ExactMolWt(molecule(name))
        out["mass_error_ppm"] = 1e6 * (_positive(mass) - expected) / expected
    for k, values, t in [("H", h_ppm, predict_h_nmr(name)), ("C", c_ppm, predict_c_nmr(name))]:
        if values is not None:
            out[k] = pd.DataFrame(
                [
                    (
                        v,
                        [
                            r.atoms
                            for r in t.itertuples()
                            if r.ppm_range and r.ppm_range[0] <= v <= r.ppm_range[1]
                        ],
                    )
                    for v in values
                ],
                columns=["ppm", "possible_sites"],
            )
    if ir is not None:
        out["IR"] = ir_compare(ir, name)
    return out
