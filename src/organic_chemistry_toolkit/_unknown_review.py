"""Offline interpretation of the assignments retained by solve_spectra."""

from collections import Counter

import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from .spectroscopy import predict_c_nmr, predict_h_nmr


def _describe(row):
    kind, obs = row.spectrum, row.observed
    if kind in ("1H", "13C"):
        if row.issue == "missing peak":
            return f"{kind} {row.environment} {row.expected} ppm"
        if kind == "1H":
            shift, splitting, count = obs
            label = f"{shift:g} ppm ({splitting}, {count:g} H)"
        else:
            label = f"{obs:g} ppm"
            phase = getattr(row, "dept135", None)
            if pd.notna(phase):
                label += f" (DEPT-135 {phase:+g})"
        site = "" if row.issue == "extra peak" else f" → {row.environment}"
        return f"{kind} #{int(row.peak)} {label}{site}"
    if kind == "MS":
        return f"MS {obs:.6f} Da vs calculated {row.expected:.6f} Da ({row.environment})"
    if kind == "EI":
        return f"EI m/z {obs:g}: {row.environment}"
    if kind == "IR":
        return f"IR {obs:g} cm⁻¹" + (f" → possible {row.environment}" if row.environment else "")
    if kind == "IR absent":
        return f"IR reported absent {obs}: {row.environment}"
    i, j = obs
    partner = "H" if kind == "COSY" else "C"
    path = {"COSY": "vicinal", "HSQC": "one-bond", "HMBC": "two/three-bond"}[kind]
    return f"{kind} H#{i}–{partner}#{j} ({path} model)"


def _link_contrast(rows, left, right, mols):
    """Look for a distinguishing unmeasured path under the current assignments."""
    sites = {}
    entered = set()
    for r in rows.itertuples():
        if r.spectrum in ("HSQC", "HMBC", "COSY"):
            entered.add((r.spectrum, *r.observed))
        elif r.spectrum in ("1H", "13C") and r.atoms and pd.notna(r.peak):
            sites[r.smiles, r.spectrum, int(r.peak)] = r.atoms
    common = [(kind, i) for s, kind, i in sites if s == left and (right, kind, i) in sites]
    if not any(kind == "1H" for kind, i in common):
        return
    distances = [Chem.GetDistanceMatrix(m) for m in mols]
    for mode, partner, paths in (("HSQC", "13C", (0,)), ("COSY", "1H", (1,)), ("HMBC", "13C", (1, 2))):
        for kind, i in common:
            if kind != "1H":
                continue
            for other, j in common:
                if other != partner or (mode == "COSY" and i >= j) or (mode, i, j) in entered:
                    continue
                supported = []
                for s, mol, d in zip((left, right), mols, distances):
                    a, b = sites[s, kind, i], sites[s, other, j]
                    if mode == "COSY" and any(mol.GetAtomWithIdx(x).GetAtomicNum() != 6 for x in a + b):
                        break
                    supported.append(any(d[x, y] in paths for x in a for y in b))
                if len(set(supported)) == 2:
                    match = left if supported[0] else right
                    yield mode, (f"look for {mode} H#{i}–{partner[-1]}#{j}; only {match} has the modeled "
                                 "path under these assignments. Absence is inconclusive.")
                    return


def _contrasts(left, right, rows, mols):
    """Compare modeled observables in the same order as the pair label."""
    yield from _link_contrast(rows, left, right, mols)
    if all(not Chem.GetFormalCharge(m) for m in mols):
        a, b = (rdMolDescriptors.CalcExactMolWt(m) for m in mols)
        if round(a, 6) != round(b, 6):
            yield "MS", f"verify neutral exact mass by HRMS ({a:.6f} vs {b:.6f} Da; check adduct)."
    for pattern, band in (("[OX2H]", "O–H stretch"), ("[C]=O", "C=O stretch")):
        query = Chem.MolFromSmarts(pattern)
        a, b = (m.HasSubstructMatch(query) for m in mols)
        if a != b:
            yield "IR", f"check IR for the {band} (group present only in {left if a else right})."
    carbons = [predict_c_nmr(m) for m in mols]
    a, b = (int((c.attached_H == 2).sum()) for c in carbons)
    if a != b:
        yield "DEPT", f"count negative CH2 signals in DEPT-135 (predicted {a} vs {b})."
    a, b = map(len, carbons)
    if a != b:
        yield "13C", f"resolve the full 13C spectrum (predicted {a} vs {b} environments; check overlap)."
    patterns = [
        Counter((r.H, r.splitting) for r in predict_h_nmr(m).itertuples() if r.splitting != "exchange")
        for m in mols
    ]
    for count, splitting in sorted(patterns[0].keys() | patterns[1].keys(), reverse=True):
        a, b = (p[count, splitting] for p in patterns)
        if a != b:
            yield "1H", (f"check 1H integration and splitting for {count} H ({splitting}) "
                         f"signals (first-order prediction: {a} vs {b}).")
            break


def _next(result):
    shown = result["candidates"].smiles.tolist()
    if not shown:
        return ["Check the formula and supply additional candidate structures before comparing spectra."]
    leaders = result["leaders"]
    if len(leaders) == 1 and len(shown) == 1:
        if result["searched"] > 1:
            return ["Increase top to show the runner-up and compare its predicted signals."]
        return ["Supply another plausible structure to test whether the observed signals distinguish it."]

    rows = result["assignments"]
    measured = set(rows.spectrum)
    if "dept135" in rows and rows.dept135.notna().any():
        measured.add("DEPT")
    if "IR absent" in measured:
        measured.add("IR")
    left = leaders[0]
    suggestions = []
    for right in leaders[1:4] or shown[1:2]:
        prefix = f"{left} vs {right}: "
        mols = [Chem.MolFromSmiles(s) for s in (left, right)]
        skeletons = []
        for mol in mols:
            copy = Chem.Mol(mol)
            Chem.RemoveStereochemistry(copy)
            skeletons.append(Chem.MolToSmiles(copy))
        if skeletons[0] == skeletons[1]:
            suggestions.append(prefix + "check stereochemistry against standards by chiral chromatography; "
                               "ordinary achiral spectra cannot distinguish enantiomers.")
            continue
        options = sorted(_contrasts(left, right, rows, mols), key=lambda item: item[0] in measured)
        if options:
            suggestions.extend(prefix + text for _, text in options[:2])
        else:
            suggestions.append(prefix + "no simple count contrast; assign CH pairs by HSQC and compare "
                               "HMBC connectivity with both structures. Missing links are inconclusive.")
    return suggestions


def _review(result):
    """Return one row per displayed candidate and pairwise follow-up observations."""
    candidates = result["candidates"]
    scores = [(r.penalty, -getattr(r, "ei_matches", 0)) for r in candidates.itertuples()]
    ranks = [scores.index(score)+1 for score in scores]
    leaders = len(result["leaders"])
    summary = f"{len(candidates)} shown of {result['searched']} searched. {result['scope']}"
    if leaders > 1:
        summary += f" Tie: {leaders} leaders."
    if result["limited"]:
        summary += " Provisional ranking: assignment search limited."
    records = []
    for rank, candidate in zip(ranks, candidates.itertuples()):
        evidence, issues = [], []
        assignments = result["assignments"]
        for row in assignments[assignments.smiles == candidate.smiles].itertuples():
            text = _describe(row)
            if row.issue:
                issues.append(f"{text}: {row.issue}")
            else:
                evidence.append(text)
            partitions = getattr(row, "envelope_partitions", None)
            if pd.notna(partitions) and partitions > 1:
                issues.append(f"1H #{int(row.peak)}: {int(partitions)} possible envelope partitions")
        if candidate.smiles in result["limited"]:
            issues.append("Assignment search limited")
        records.append((rank, candidate.smiles, candidate.penalty, "; ".join(evidence) or "—",
                        "; ".join(issues) or "No flagged conflicts", summary))
    table = pd.DataFrame(records, columns=["rank", "smiles", "penalty", "evidence_for",
                                           "conflicts_or_uncertainties", "scope"])
    table.attrs["note"] = result["note"]
    return table, _next(result)
