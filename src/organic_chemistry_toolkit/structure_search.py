"""Bounded structure generation and assignment of observed spectral signals."""

from math import isfinite
from heapq import heappop, heappush
from itertools import count, combinations
from functools import lru_cache

from IPython.display import display
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, rdMolDescriptors
from scipy.optimize import linear_sum_assignment

from .composition import formula_analysis, _parse_smiles
from .spectroscopy import predict_h_nmr, predict_c_nmr
from .laboratory import ir_compare


@lru_cache(maxsize=96)
def _trees(c, o, n=0, rings=0):
    """Grow neutral trees, treating a benzene ring as a six-site building block."""
    if rings == 1 and not (c or o or n):
        return frozenset(["c1ccccc1"])
    if c == 1 and not (o or n or rings):
        return frozenset(["C"])
    structures = set()
    counts = (c, o, n, rings)
    for i, element in enumerate(("C", "O", "N", "c1ccccc1")):
        if not counts[i] or (i in (0, 3) and c + rings == 1):
            continue
        remaining = list(counts)
        remaining[i] -= 1
        fragment = Chem.MolFromSmiles(element)
        for parent in _trees(*remaining):
            m = Chem.MolFromSmiles(parent)
            for atom in m.GetAtoms():
                if not atom.GetTotalNumHs() or (atom.GetSymbol() == element == "O"):
                    continue
                child = Chem.RWMol(Chem.CombineMols(m, fragment))
                child.AddBond(atom.GetIdx(), m.GetNumAtoms(), Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return frozenset(structures)


def _halogenate(trees, element):
    structures = set()
    for parent in trees:
        m = Chem.MolFromSmiles(parent)
        for atom in m.GetAtoms():
            if atom.GetTotalNumHs() and atom.GetAtomicNum() == 6:
                child = Chem.RWMol(m)
                child.AddBond(atom.GetIdx(), child.AddAtom(Chem.Atom(element)), Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return structures


def _double_bonds(trees, *, allow_triples=False):
    structures = set()
    for s in trees:
        m = Chem.MolFromSmiles(s)
        for b in m.GetBonds():
            if b.GetBeginAtom().GetIsAromatic() or b.GetEndAtom().GetIsAromatic():
                continue
            order = b.GetBondType()
            if order != Chem.BondType.SINGLE and not (allow_triples and order == Chem.BondType.DOUBLE):
                continue
            if b.GetBeginAtom().GetTotalNumHs() and b.GetEndAtom().GetTotalNumHs():
                child = Chem.Mol(m)
                child.GetBondWithIdx(b.GetIdx()).SetBondType(
                    Chem.BondType.TRIPLE if order == Chem.BondType.DOUBLE else Chem.BondType.DOUBLE
                )
                Chem.SanitizeMol(child)
                structures.add(Chem.MolToSmiles(child))
    return structures


def _monocycles(trees):
    rings = set()
    for s in trees:
        m = Chem.MolFromSmiles(s)
        ends = [a.GetIdx() for a in m.GetAtoms() if a.GetTotalNumHs()]
        for pos, i in enumerate(ends):
            for j in ends[pos + 1:]:
                if m.GetBondBetweenAtoms(i, j) or all(m.GetAtomWithIdx(k).GetAtomicNum() == 8 for k in (i, j)):
                    continue
                child = Chem.RWMol(m)
                child.AddBond(i, j, Chem.BondType.SINGLE)
                Chem.SanitizeMol(child)
                rings.add(Chem.MolToSmiles(child))
    return rings


def _enumerate(info):
    atoms, dbe = info["atoms"], info["unsaturation"]
    c, o, n = (atoms.get(x, 0) for x in ("C", "O", "N"))
    elements = set(atoms) - {"H"}
    halogens = ("F", "Cl", "Br", "I")
    if c and elements <= {"C", "O"} and c + o <= 7 and o <= 2 and dbe in (0, 1):
        trees = _trees(c, o)
        return (_double_bonds(trees) if dbe else trees), "Acyclic C/H/O; no O–O bonds."
    if c and elements <= {"C", "O"} and c + o <= 6 and o <= 2 and dbe == 2:
        trees = _trees(c, o)
        acyclic = _double_bonds(_double_bonds(trees), allow_triples=True)
        return acyclic | _double_bonds(_monocycles(trees)), (
            "C/H/O: two double bonds, one triple bond or one ring plus a double bond. "
            "No bicyclics or O–O bonds; formal graphs may be strained or unstable."
        )
    if 1 <= c <= 6 and elements == {"C", "N"} and n == 1 and dbe == 0:
        return _trees(c, 0, 1), "Saturated acyclic monoamines."
    if (c >= 1 and n == 1 and o <= 1 and elements <= {"C", "N", "O"}
            and dbe in (0, 1, 2) and c + o + n <= (5 if dbe == 2 else 6)):
        trees = _trees(c, o, n)
        if not dbe:
            return trees, "Neutral acyclic C/H/N/O with one trivalent N and one O."
        unsaturated = _double_bonds(trees)
        cycles = _monocycles(trees)
        if dbe == 1:
            pool = unsaturated | cycles
            families = "One double bond or one ring."
        else:
            pool = _double_bonds(unsaturated, allow_triples=True) | _double_bonds(cycles)
            families = "Two double bonds, one triple bond, or a ring and double bond. No bicyclics."
        return pool, ("Neutral C/H/N with at most one O and one trivalent N. " + families
                      + " Formal graphs include potentially unstable structures; no zwitterions.")
    if (1 <= c <= 5 and elements <= {"C", *halogens} and dbe == 0
            and 1 <= sum(atoms.get(x, 0) for x in halogens) <= 3):
        trees = _trees(c, 0)
        for symbol in halogens:
            for _ in range(atoms.get(symbol, 0)):
                trees = _halogenate(trees, symbol)
        return trees, "Saturated acyclic haloalkanes."
    if elements <= {"C", "O"} and dbe in (4, 5, 8, 9):
        rings = int(dbe // 4)
        side = c - 6 * rings
        if 0 <= side and side + o <= 4 and o <= 2:
            trees = _trees(side, o, rings=rings)
            return (_double_bonds(trees) if dbe % 4 else trees), (
                f"Assumes {rings} separate benzene ring(s), acyclic side chains, no O–O bonds. "
                "Other ring systems and unsaturation patterns excluded."
            )
    raise ValueError(
        "Auto search: small C/H/O or single-N C/H/N/O (0–2 DBE), saturated monoamines or haloalkanes, "
        "or one/two benzene rings with small C/H/O substituents. Otherwise supply candidates."
    )


_multiplets = dict(
    singlet="s",
    doublet="d",
    triplet="t",
    quartet="q",
    quintet="quint",
    sextet="sext",
    septet="sept",
    octet="oct",
    multiplet="m",
    dd="dd",
    dq="dq",
    td="td",
    dt="dt",
    exchange="exchange",
)


def _number(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x):
        raise ValueError("Use finite numeric peak values.")
    return float(x)


def _proton(peak):
    if not isinstance(peak, (tuple, list)) or len(peak) != 3:
        raise ValueError("Use (ppm, splitting, proton count) per proton signal.")
    ppm, m, h = peak
    m = str(m).strip().lower()
    m = _multiplets.get(m, m)
    if m not in {*_multiplets.values(), "?"} or _number(h) <= 0:
        raise ValueError("Use positive integrations and a splitting such as 's', 'triplet' or '?'.")
    return _number(ppm), m, h


def _cost(peak, signal, proton):
    ppm, m, h = peak
    reasons = []
    penalty = 0
    if signal.ppm_range:
        lo, hi = signal.ppm_range
        distance = max(lo - ppm, 0, ppm - hi)
        if distance:
            penalty += min(5, 1 + distance / (0.4 if proton else 10))
            reasons.append(f"outside {lo}–{hi} ppm")
    else:
        penalty += 2
        reasons.append("unknown shift range")
    if proton:
        if abs(h - signal.H) > 0.25:
            penalty += min(4, abs(h - signal.H) * 2)
            reasons.append(f"expected {signal.H} H")
        if m not in ("?", signal.splitting) and signal.splitting != "exchange":
            penalty += 1 if "m" in (m, signal.splitting) else 2
            reasons.append("expected " + signal.splitting)
    return penalty, ", ".join(reasons)


def _envelopes(peaks, predicted):
    """Partition intact aromatic sites across unresolved multiplets, without reuse."""
    aromatic = [s for s in predicted if s.environment == "aromatic"]
    region = [p for p in peaks if 6.4 <= p[0] <= 8.6]
    if (not region or len(region) >= len(aromatic) or any(p[1] != "m" for p in region)
            or abs(sum(s.H for s in aromatic) - sum(p[2] for p in region)) > 0.25
            or (len(region) > 1 and len(aromatic) > 8)):
        return predicted, 0

    def partition(remaining, index):
        if index == len(region) - 1:
            if abs(sum(s.H for s in remaining) - region[index][2]) <= 0.25:
                yield [remaining]
            return
        for size in range(1, len(remaining)):
            for group in combinations(remaining, size):
                if abs(sum(s.H for s in group) - region[index][2]) <= 0.25:
                    rest = [s for s in remaining if s not in group]
                    for tail in partition(rest, index + 1):
                        yield [group, *tail]

    variants = list(partition(aromatic, 0))
    if not variants:
        return predicted, 0
    # Report ambiguity rather than claiming unique assignments within the envelope.
    out = [s for s in predicted if s.environment != "aromatic"]
    for group in variants[0]:
        out.append(group[0]._replace(atoms=tuple(sorted(i for s in group for i in s.atoms)),
                                     environment="aromatic envelope", H=sum(s.H for s in group), splitting="m"))
    return out, len(variants)


def _match_problem(peaks, signals, nucleus, partial, dept):
    # Dummy rows and columns permit both missing and extra signals even
    # when the measured and calculated signal counts happen to coincide.
    predicted = list(signals.itertuples())
    partitions = 0
    if nucleus == "1H":
        predicted, partitions = _envelopes(peaks, predicted)
    n, k = len(peaks), len(predicted)
    matrix = np.zeros((n + k, n + k))
    matrix[:n, k:] = 4
    matrix[n:, :k] = 0 if partial else 3
    why = {}
    for i, p in enumerate(peaks):
        for j, s in enumerate(predicted):
            matrix[i, j], why[i, j] = _cost(p, s, nucleus == "1H")
            if nucleus == "13C" and dept and dept[i] is not None:
                phase = (0, 1, -1, 1, 0)[s.attached_H]
                if phase != dept[i]:
                    matrix[i, j] += 3
                    why[i, j] = (why[i, j] + f", expected DEPT-135 {phase:+d}").lstrip(", ")
    return peaks, predicted, matrix, why, partitions


def _assign(problem, nucleus, forbidden, partial):
    peaks, predicted, matrix, why, partitions = problem
    n, k = len(peaks), len(predicted)
    if forbidden:
        matrix = matrix.copy()
        for kind, i, j in forbidden:
            if kind == nucleus:
                matrix[i, j if j < k else slice(k, None)] = np.inf
    for i, j in zip(*linear_sum_assignment(matrix)):
        if i >= n and j >= k:
            continue
        if partial and i >= n:
            continue
        s = predicted[j] if j < k else None
        yield dict(
            spectrum=nucleus,
            peak=int(i + 1) if i < n else None,
            _column=min(j, k),
            observed=(peaks[i] if nucleus == "1H" else peaks[i][0]) if i < n else None,
            atoms=s.atoms if s else (),
            environment=s.environment if s else None,
            envelope_partitions=partitions if s and s.environment == "aromatic envelope" else None,
            expected=s.ppm_range if s else None,
            penalty=matrix[i, j],
            issue="missing peak" if i >= n else "extra peak" if j >= k else why[i, j],
        )


def _links(correlations, h, c):
    links = []
    for entry in correlations or []:
        if not isinstance(entry, (list, tuple)) or len(entry) != 3:
            raise ValueError("Use (experiment, proton peak number, partner peak number).")
        mode, i, j = entry
        if mode not in ("COSY", "HSQC", "HMBC"):
            raise ValueError("Choose COSY, HSQC or HMBC.")
        if (type(i) != int or type(j) != int or not 1 <= i <= len(h)
                or not 1 <= j <= (len(h) if mode == "COSY" else len(c))):
            raise ValueError("Cross-peaks reference input peaks starting at 1.")
        if mode == "COSY":
            if i == j:
                raise ValueError("COSY needs two distinct peaks.")
            i, j = sorted((i, j))
        if (mode, i, j) not in links:
            links.append((mode, i, j))
    return links


def _joint_assignment(m, h, c, partial, dept, links):
    """Branch only on endpoints of conflicting links; 1D cost is a lower bound."""
    problems = {}
    if h:
        problems["1H"] = _match_problem(h, predict_h_nmr(m), "1H", partial, None)
    if c:
        problems["13C"] = _match_problem(c, predict_c_nmr(m), "13C", partial, dept)
    distances = Chem.GetDistanceMatrix(m) if links else None
    queue, serial = [], count()
    ambiguous = bool(links and problems["1H"][-1] > 1)
    pairs = [(mode, ("1H", i), ("1H" if mode == "COSY" else "13C", j))
             for mode, i, j in links]

    def supported(mode, left, right):
        allowed = {"COSY": (1,), "HSQC": (0,), "HMBC": (1, 2)}[mode]
        if mode == "COSY" and any(m.GetAtomWithIdx(x).GetAtomicNum() != 6 for x in left + right):
            return False
        return any(distances[x, y] in allowed for x in left for y in right)

    def enqueue(blocked, fixed):
        # With one endpoint fixed, the link cost is an ordinary per-column
        # cost for the other peak. Include it exactly once in the lower bound.
        matrices = {k: p[2].copy() for k, p in problems.items()}
        for (kind, peak), row in fixed.items():
            col = row["_column"]
            costs = matrices[kind][peak - 1]
            costs[:col] = np.inf
            if col < len(problems[kind][1]):
                costs[col + 1:] = np.inf
        for mode, a, b in pairs:
            if a not in fixed:
                a, b = b, a
            if a not in fixed:
                continue
            kind, peak = b
            predicted = problems[kind][1]
            costs = matrices[kind][peak - 1]
            costs[len(predicted):] += 3
            for j, signal in enumerate(predicted):
                if not supported(mode, fixed[a]["atoms"], signal.atoms):
                    costs[j] += 3
        try:
            rows = [r for kind, p in problems.items()
                    for r in _assign((*p[:2], matrices[kind], *p[3:]), kind, blocked, partial)]
        except ValueError as exc:
            if "infeasible" in str(exc):
                return
            raise
        lower = sum(r["penalty"] for r in rows)
        for r in rows:
            if r["peak"]:
                r["penalty"] = problems[r["spectrum"]][2][r["peak"] - 1, r["_column"]]
        heappush(queue, (lower, next(serial), blocked, fixed, rows))

    enqueue(frozenset(), {})
    best = float("inf")
    expanded = 0
    while queue and queue[0][0] < best:
        lower, _, blocked, fixed, rows = heappop(queue)
        mapped = {(r["spectrum"], r["peak"]): r for r in rows if r["peak"]}
        conflicts = []
        for mode, left, right in pairs:
            a, b = mapped[left], mapped[right]
            ok = supported(mode, a["atoms"], b["atoms"])
            if not ok and left not in fixed and right not in fixed:
                conflicts.extend((left, right))
            rows.append(dict(spectrum=mode, observed=(left[1], right[1]), atoms=a["atoms"] + b["atoms"],
                             environment="H–H" if mode == "COSY" else "H–C",
                             penalty=0 if ok else 3, issue="" if ok else "unsupported cross-peak"))
        cost = sum(r["penalty"] for r in rows)
        if cost < best:
            best, chosen = cost, rows
        if conflicts and lower < best:
            if expanded >= 128:
                return chosen, True
            expanded += 1
            # Disjoint branches: keep this match (including an unmatched
            # dummy column), or forbid it. No duplicate search subtrees.
            key = max(conflicts, key=conflicts.count)
            kind, peak = key
            enqueue(blocked, {**fixed, key: mapped[key]})
            enqueue(blocked | {(kind, peak - 1, mapped[key]["_column"])}, fixed)
    return chosen, ambiguous


def _ei_rows(mol, masses):
    from .analysis import _ei_fragments
    ions = list(_ei_fragments(mol).itertuples())
    for index, mass in enumerate(masses, 1):
        hits = [ion for ion in ions if ion.nominal_mz == mass]
        labels = [f"{ion.pathway} {ion.ion} (cut {ion.cut[0]}–{ion.cut[1]})" for ion in hits]
        yield dict(spectrum="EI", peak=index, observed=mass, expected=mass if hits else None,
                   atoms=tuple(sorted({i for hit in hits for i in hit.cut})),
                   environment="; ".join(labels) or "No modeled cleavage; inconclusive",
                   penalty=0, issue="", supported=bool(hits))


def solve_spectra(formula=None, h_nmr=None, c_nmr=None, ir=None, *, candidates=None, top=5, show=False,
                  absent=None, partial=False, dept135=None, correlations=None, mass=None, ppm=5,
                  ei_mz=None):
    """Rank structures by relative penalties. Use formula=None with a supplied shortlist.

    Enter 1H (ppm, splitting, H count), 13C ppm, IR cm⁻¹ and optional absent IR keys.
    partial=True permits unlisted NMR peaks. dept135 parallels 13C (+1, -1, 0 or None).
    Correlations are ('HSQC' or 'HMBC', H number, C number) or ('COSY', H number,
    H number), starting at 1 in input order. Mass is neutral monoisotopic Da.
    ei_mz: distinct nominal positive EI fragment masses. Single-cleavage
    matches break penalty ties only. No abundance or absence model.
    """
    if formula is None and candidates is None:
        raise ValueError("Supply a formula or a candidate list.")
    info = formula_analysis(formula) if formula is not None else None
    if type(top) != int or not 1 <= top <= 100:
        raise ValueError("Choose top from 1 to 100.")
    if type(partial) != bool:
        raise ValueError("Use True or False for partial.")
    for seq in (h_nmr, c_nmr, ir, candidates, absent, correlations, dept135, ei_mz):
        if seq is not None and not isinstance(seq, (list, tuple)):
            raise ValueError("Enter lists of signals or structures.")
    h = [_proton(p) for p in h_nmr or []]
    c = [(_number(p), None, None) for p in c_nmr or []]
    bands = [_number(p) for p in ir or []]
    ions = list(dict.fromkeys(_number(p) for p in ei_mz or []))
    if len(ions) > 100 or any(p <= 0 or not p.is_integer() for p in ions):
        raise ValueError("Use up to 100 positive integer nominal EI fragment masses.")
    if mass is not None and (_number(mass) <= 0 or _number(ppm) <= 0):
        raise ValueError("Neutral mass and ppm tolerance must be positive.")
    if dept135 is not None and (len(dept135) != len(c) or any(
            x is not None and (type(x) != int or x not in (-1, 0, 1)) for x in dept135)):
        raise ValueError("Enter one DEPT-135 phase per carbon peak: 1, -1, 0 or None.")
    links = _links(correlations, h, c)
    if not (h or c or bands or absent or ions or mass is not None) or any(p <= 0 for p in bands):
        raise ValueError("Enter spectral data; IR values must be positive.")
    if candidates is None:
        pool, scope = _enumerate(info)
        scope += " No stereoisomer enumeration."
    else:
        pool, scope = candidates, "Only supplied candidates were searched."
    if any(not isinstance(s, str) for s in pool):
        raise ValueError("Use SMILES strings for candidate structures.")
    structures = {}
    rejected = []
    for s in sorted(pool):
        m = _parse_smiles(s)
        if (
            (info is not None and rdMolDescriptors.CalcMolFormula(m) != info["formula"])
            or (mass is not None and Chem.GetFormalCharge(m) != 0)
            or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        ):
            rejected.append(s)
            continue
        key = Chem.MolToSmiles(m)
        structures[key] = Chem.MolFromSmiles(key)
    results = []
    details = {}
    limited = []
    for key, m in structures.items():
        rows, capped = _joint_assignment(m, h, c, partial, dept135, links)
        if capped:
            limited.append(key)
        for r in rows:
            r.pop("_column", None)
            if dept135 and r["spectrum"] == "13C" and r["peak"]:
                r["dept135"] = dept135[r["peak"] - 1]
        if mass is not None:
            exact = rdMolDescriptors.CalcExactMolWt(m)
            error = (exact - mass) / mass * 1e6
            rows.append(dict(spectrum="MS", observed=mass, expected=exact,
                             environment=f"Neutral mass: {error:+.2f} ppm", penalty=0 if abs(error) <= ppm else 5,
                             issue="" if abs(error) <= ppm else "outside mass tolerance"))
        if bands or absent:
            report = ir_compare(bands, m, absent=absent)
            matches = report["consistent"]
            for number, band in enumerate(bands, 1):
                labels = matches.loc[matches["Observed (cm⁻¹)"] == band, "Possible assignment"].tolist()
                rows.append(
                    dict(
                        spectrum="IR",
                        peak=number,
                        atoms=tuple(sorted({i for label in labels for i in report["sites"][label]})),
                        observed=band,
                        environment=" / ".join(labels),
                        penalty=0 if labels else 3,
                        issue="" if labels else "unassigned band",
                    )
                )
            for conflict in report["conflicts"].itertuples():
                rows.append(dict(spectrum="IR absent", observed=conflict.feature, atoms=conflict.atoms,
                                 environment=conflict.region, penalty=3, issue=conflict.reason))
        if ions:
            rows.extend(_ei_rows(m, ions))
        if not rows:
            rows.append(dict(spectrum="IR absent", observed=tuple(absent), atoms=(),
                             environment="No flagged groups", penalty=0, issue=""))
        details[key] = rows
        results.append(
            dict(
                smiles=key,
                penalty=round(sum(r["penalty"] for r in rows), 6),
                conflicts=sum(bool(r["issue"]) for r in rows),
            )
        )
        if ions:
            results[-1]["ei_matches"] = sum(r.get("supported", False) for r in rows if r["spectrum"] == "EI")

    def rank(r):
        return r["penalty"], -r.get("ei_matches", 0)

    results.sort(key=lambda r: (rank(r), r["smiles"]))
    leaders = [r["smiles"] for r in results if rank(r) == rank(results[0])]
    selected = results[:top]
    if show and selected:
        display(
            Draw.MolsToGridImage(
                [structures[r["smiles"]] for r in selected[:12]],
                legends=[f"{r['smiles']} | penalty {r['penalty']:.2f}" for r in selected[:12]],
                molsPerRow=3,
            )
        )
    return dict(
        status="limited" if limited else "no candidates"
        if not leaders
        else "tie"
        if len(leaders) > 1
        else "conflicts"
        if results[0]["conflicts"]
        else "best fit",
        scope=scope,
        searched=len(results),
        rejected=rejected,
        limited=limited,
        leaders=leaders,
        candidates=pd.DataFrame(selected, columns=["smiles", "penalty", "conflicts"] + (["ei_matches"] if ions else [])),
        assignments=pd.DataFrame(
            [dict(smiles=r["smiles"], **a) for r in selected for a in details[r["smiles"]]]
        ),
        note=("Relative penalties, not probabilities. "
              + ("EI matches break ties only. Formal single cleavages are incomplete; unmatched peaks "
                 "do not rule out a structure. No intensity, isotope or rearrangement scoring. " if ions else "")
              + ("Unlisted NMR peaks allowed. " if partial else "Assumes complete supplied NMR lists. ")
              + ("Assignment search capped or ambiguous envelope with links; leaders provisional. " if limited else "")
              + "One possible assignment; uses absolute H counts, first-order splitting and graph paths. "
              "IR checks only entered evidence. Peak numbers start at 1; atom indices start at 0 in returned SMILES."),
    )
