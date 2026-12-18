"""Offline comparison of a supplied structure shortlist."""

import json
import math

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from .composition import _parse_smiles, degrees_of_unsaturation, formula_analysis
from .structure_search import solve_spectra, _enumerate, _trees, _monocycles
from .spectroscopy import isotope_pattern


def _records(frame):
    # Mixed spectra leave pandas NaNs in inapplicable columns.
    return json.loads(frame.to_json(orient="records", double_precision=15))


def _compare_candidates(candidates, *, formula=None, dbe=None, h_nmr=None, c_nmr=None,
                        ir=None, dept135=None, mass=None, ei_mz=None, correlations=None,
                        partial=True, carbon_count=None, isotope_ratio=None):
    scope = "Only supplied candidates compared."
    generate = candidates == [] and bool(formula)
    if generate:
        info = formula_analysis(formula)
        pool, scope = _enumerate(info)
        atoms = info["atoms"]
        if info["unsaturation"] == 1 and set(atoms) <= {"C", "H", "O"}:
            pool = pool | _monocycles(_trees(atoms["C"], atoms.get("O", 0)))
            scope = "C/H/O: a double bond or one ring, excluding O–O bonds."
        candidates = sorted(pool)
        scope = f"Generated {len(pool)} connectivities. {scope} No stereoisomer expansion."
    elif not isinstance(candidates, (list, tuple)) or not 1 <= len(candidates) <= 100:
        raise ValueError("Enter 1 to 100 candidate SMILES.")
    if carbon_count is not None and (type(carbon_count) is not int or carbon_count < 1):
        raise ValueError("Use a positive whole number of distinct carbon environments.")
    if isotope_ratio is not None and (not math.isfinite(isotope_ratio) or isotope_ratio < 0):
        raise ValueError("Use a nonnegative M+2/M intensity ratio.")
    if dbe is not None and (type(dbe) is not int or dbe < 0):
        raise ValueError("DBE must be a nonnegative integer.")
    if formula is not None:
        formula = formula_analysis(formula)["formula"]
        derived = degrees_of_unsaturation(formula)
        if dbe is not None and dbe != derived:
            raise ValueError(f"{formula} implies DBE {derived}; check the entered DBE.")
        dbe = derived

    pool, excluded, ratios = {}, [], {}
    for index, raw in enumerate(candidates, 1):
        try:
            mol = _parse_smiles(raw)
            if (len(Chem.GetMolFrags(mol)) != 1 or Chem.GetFormalCharge(mol)
                    or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
                raise ValueError("Use one neutral, closed-shell, unlabeled molecule.")
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            key = Chem.MolToSmiles(mol)
            composition = rdMolDescriptors.CalcMolFormula(mol)
            unsaturation = degrees_of_unsaturation(composition)
        except ValueError as exc:
            raise ValueError(f"Candidate {index}: {exc}") from exc
        facts = dict(smiles=key, formula=composition, dbe=unsaturation)
        if formula and composition != formula:
            excluded.append(dict(**facts, reason="formula mismatch"))
        elif dbe is not None and dbe != unsaturation:
            excluded.append(dict(**facts, reason="DBE mismatch"))
        else:
            if carbon_count is not None:
                ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
                count = len({ranks[a.GetIdx()] for a in mol.GetAtoms() if a.GetAtomicNum() == 6})
                facts["carbon_environments"] = count
                if count != carbon_count:
                    excluded.append(dict(**facts, reason="carbon symmetry mismatch"))
                    continue
            if isotope_ratio is not None:
                if composition not in ratios:
                    p = isotope_pattern(mol, 2, show=False).probability
                    ratios[composition] = float(p.get(2, 0)/p[0])
                facts["M+2/M"] = ratios[composition]
                if abs(ratios[composition] - isotope_ratio) > .05:
                    excluded.append(dict(**facts, reason="isotope ratio mismatch"))
                    continue
            pool[key] = facts

    evidence = dict(h_nmr=h_nmr, c_nmr=c_nmr, ir=ir, dept135=dept135, mass=mass,
                    ei_mz=ei_mz, correlations=correlations, partial=partial)
    supplied = {"formula": formula, "DBE": dbe is not None, "IR": ir, "1H": h_nmr,
                "13C": c_nmr, "DEPT-135": any(p is not None for p in dept135 or []),
                "neutral mass": mass is not None, "EI": ei_mz}
    for mode in ("COSY", "HSQC", "HMBC"):
        supplied[mode] = any(link and link[0] == mode for link in correlations or [])
    note = (scope + " A fit cannot establish identity or absolute "
            "stereochemistry. Missing experiments do not count against a candidate. ")
    if any((h_nmr, c_nmr, ir, dept135, mass is not None, ei_mz, correlations)):
        result = solve_spectra(candidates=list(pool), top=100, **evidence)
        rows = _records(result["candidates"])
        assignments = _records(result["assignments"])
        for row in rows:
            row.update(pool[row["smiles"]])
        leaders, limited = result["leaders"], result["limited"]
        status = result["status"]
        note += result["note"]
        if len(pool) > 100:
            note += " Showing the first 100 ranked candidates; all leaders retained."
        if rows and ei_mz and not any(row["ei_matches"] for row in rows) and not any(
                (h_nmr, c_nmr, ir, mass is not None)):
            status, leaders = "inconclusive EI", []
    else:
        rows, assignments, limited, leaders = list(pool.values()), [], [], []
        status = "no candidates" if not rows else "no spectral evidence"
        note += "These are composition checks only; no spectral ranking."
    evidence.update(carbon_count=carbon_count, isotope_ratio=isotope_ratio)
    return dict(status=status, formula=formula, dbe=dbe, candidates=rows, excluded=excluded,
                leaders=leaders, limited=limited, assignments=assignments,
                missing=[name for name, present in supplied.items() if not present],
                observations=json.loads(json.dumps(evidence, allow_nan=False)), note=note)
