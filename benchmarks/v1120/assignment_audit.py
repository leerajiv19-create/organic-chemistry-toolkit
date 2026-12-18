"""Check joint search against exhaustive pairings, sharing only the 1D scoring inputs."""
from itertools import product

import numpy as np
from rdkit import Chem

from organic_chemistry_toolkit import structure_search as ss
from organic_chemistry_toolkit._elucidation_view import _parse_fields, _LABELS, _EXAMPLES


def options(problem, partial):
    peaks, signals, matrix, *_ = problem
    k = len(signals)
    rows = []
    for cols in product(range(k + 1), repeat=len(peaks)):
        used = [i for i in cols if i < k]
        if len(set(used)) != len(used):
            continue
        cost = sum(matrix[i, j] for i, j in enumerate(cols))
        rows.append((cols, cost + (0 if partial else 3 * (k - len(used)))))
    return np.array([c for c, _ in rows]), np.array([v for _, v in rows]), [s.atoms for s in signals] + [()]


def check(m, h, c, partial, dept, links):
    hc, hv, ha = options(ss._match_problem(h, ss.predict_h_nmr(m), "1H", partial, None), partial)
    cc, cv, ca = options(ss._match_problem(c, ss.predict_c_nmr(m), "13C", partial, dept), partial)
    costs = hv[:, None] + cv[None, :]
    dist = Chem.GetDistanceMatrix(m)
    for mode, i, j in links:
        cosy = mode == "COSY"
        lengths = {"COSY": [1], "HSQC": [0], "HMBC": [1, 2]}[mode]
        penalty = np.array([[0 if any(dist[x, y] in lengths for x in a for y in b)
                             and (not cosy or all(m.GetAtomWithIdx(t).GetSymbol() == "C" for t in (*a, *b)))
                             else 3 for b in (ha if cosy else ca)] for a in ha])
        costs += penalty[hc[:, i-1, None], hc[:, j-1, None] if cosy else cc[None, :, j-1]]
    rows, limited = ss._joint_assignment(m, h, c, partial, dept, links)
    actual = sum(r["penalty"] for r in rows)
    if limited or not np.isclose(actual, costs.min()):
        raise AssertionError((Chem.MolToSmiles(m), partial, limited, actual, costs.min()))
    return costs.size


if __name__ == "__main__":
    values = _parse_fields(dict.fromkeys(_LABELS, "") | _EXAMPLES["Distinguish two esters"] | dict(partial=True))
    pool, _ = ss._enumerate(ss.formula_analysis(values["formula"]))
    pool |= ss._monocycles(ss._trees(4, 2))
    assert len(pool) == 96
    h = [ss._proton(v) for v in values["h_nmr"]]
    c = [(v, None, None) for v in values["c_nmr"]]
    for partial in (True, False):
        total = sum(check(Chem.MolFromSmiles(s), h, c, partial, values["dept135"], values["correlations"])
                    for s in sorted(pool))
        print(f"{partial=}: {len(pool)} structures, {total} pairings, all optima matched")
