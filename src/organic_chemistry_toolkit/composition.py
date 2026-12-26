"""Offline formula and structure checks. Formula inputs and SMILES are deliberately distinct."""

from collections import Counter
from functools import reduce
from math import gcd, isfinite, lcm
from fractions import Fraction
import re

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

_table = Chem.GetPeriodicTable()
_elements = {_table.GetElementSymbol(i) for i in range(1, 119)}
_organic = set("CHNOSFI") | {"Cl", "Br"}


def _counts(formula, *, deuterium=False):
    if not isinstance(formula, str) or not formula or len(formula) > 512:
        raise ValueError("Enter a plain formula such as C6H5Cl.")
    counts = Counter()
    pos = 0
    for match in re.finditer(r"([A-Z][a-z]?)([1-9][0-9]{0,5})?", formula):
        symbol, n = match.groups()
        if match.start() != pos or (symbol not in _elements and not (deuterium and symbol == "D")):
            raise ValueError("Use element symbols and positive integers only; expand parentheses first.")
        counts[symbol] += int(n or 1)
        pos = match.end()
    if pos != len(formula):
        raise ValueError("Use a neutral formula without charges, spaces or isotope labels.")
    return counts


def _format(counts):
    order = sorted(counts)
    if "C" in counts:
        order = ["C", "H"] + [x for x in order if x not in {"C", "H"}]
    return "".join(x + (str(counts[x]) if counts[x] != 1 else "") for x in order if counts.get(x))


def degrees_of_unsaturation(formula):
    """Return rings plus pi bonds for a neutral closed-shell CHNOS/halogen formula. Assumes divalent S."""
    c = _counts(formula)
    if set(c) - _organic or not c["C"]:
        raise ValueError("Requires carbon, with optional H, N, O, S, F, Cl, Br or I.")
    twice = 2 * c["C"] + 2 + c["N"] - c["H"] - sum(c[x] for x in ("F", "Cl", "Br", "I"))
    if twice < 0 or twice % 2:
        raise ValueError(
            "Negative or fractional unsaturation: check the formula, charge and radical state."
        )
    return twice // 2


def formula_analysis(formula):
    """Return Hill formula, empirical formula, average g/mol, monoisotopic mass and mass percentages. Use C6H12O6, not SMILES."""
    counts = _counts(formula)
    common = reduce(gcd, counts.values())
    masses = {x: n * _table.GetAtomicWeight(x) for x, n in counts.items()}
    total = sum(masses.values())
    try:
        dou = degrees_of_unsaturation(formula)
        note = "Neutral, closed-shell model; an integer is not proof of a structure."
    except ValueError as exc:
        dou, note = None, str(exc)
    return dict(
        formula=_format(counts),
        atoms=dict(counts),
        empirical_formula=_format({x: n // common for x, n in counts.items()}),
        molar_mass=total,
        exact_mass=sum(n * _table.GetMostCommonIsotopeMass(x) for x, n in counts.items()),
        mass_percent={x: 100 * m / total for x, m in masses.items()},
        unsaturation=dou,
        note=note,
    )


def _number(value):
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not isfinite(value)
        or value <= 0
    ):
        raise ValueError("Enter a positive finite measurement.")
    return float(value)


def combustion_analysis(sample_g, co2_g, h2o_g, molar_mass=None):
    """Estimate a C/H/O formula from complete combustion (grams). Optional molar mass in g/mol. Assumes no other elements and fits small integer ratios within 2%."""
    sample, co2, water = map(_number, (sample_g, co2_g, h2o_g))
    c, h, o = map(_table.GetAtomicWeight, "CHO")
    moles = {"C": co2 / (c + 2 * o), "H": 2 * water / (2 * h + o)}
    oxygen = sample - c * moles["C"] - h * moles["H"]
    if oxygen < -0.002 * sample:
        raise ValueError("Recovered C and H exceed the sample mass. Check units and measurements.")
    if oxygen > 0.002 * sample:
        moles["O"] = oxygen / o
    minimum = min(moles.values())
    ratios = {x: n / minimum for x, n in moles.items()}
    for scale in range(1, 17):
        counts = {x: round(r * scale) for x, r in ratios.items()}
        error = max(abs(counts[x] / (r * scale) - 1) for x, r in ratios.items())
        if error <= 0.02:
            break
    else:
        raise ValueError("No simple empirical ratio fits; check composition and measurement error.")
    empirical = _format(counts)
    mass = formula_analysis(empirical)["molar_mass"]
    result = dict(
        moles=moles,
        oxygen_by_difference_g=oxygen,
        ratios=ratios,
        empirical_formula=empirical,
        empirical_mass=mass,
        max_ratio_error_pct=100 * error,
        molecular_formula=None,
        note="Oxygen by difference; residuals within 0.2% of sample mass are treated as zero.",
    )
    if molar_mass is not None:
        multiplier = round(_number(molar_mass) / mass)
        if multiplier < 1 or abs(multiplier * mass / molar_mass - 1) > 0.02:
            raise ValueError(
                "Molar mass is not consistent with an integer multiple of the empirical mass."
            )
        formula = _format({x: n * multiplier for x, n in counts.items()})
        result.update(
            molecular_formula=formula,
            multiplier=multiplier,
            unsaturation=degrees_of_unsaturation(formula),
        )
    return result


def _parse_smiles(s):
    params = Chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    with Chem.rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(s, params) if isinstance(s, str) and s.strip() else None
    if mol is None or any(not a.GetAtomicNum() for a in mol.GetAtoms()):
        raise ValueError(
            "Enter valid SMILES with explicit elements. Names and wildcard atoms are not accepted."
        )
    return mol


def verify_smiles(
    smiles,
    formula=None,
    mw=None,
    heavy_atoms=None,
    formal_charge=None,
    total_atoms=None,
    valence_electrons=None,
    tolerance=0.05,
):
    """Sanitize SMILES offline and check optional constraints. Formula counts elements (charge separately); mw uses average mass ± tolerance in g/mol."""
    mol = _parse_smiles(smiles)
    explicit = Chem.AddHs(mol)
    counts = Counter(a.GetSymbol() for a in explicit.GetAtoms())
    actual = dict(
        formula=_format(counts),
        mw=Descriptors.MolWt(mol),
        heavy_atoms=mol.GetNumHeavyAtoms(),
        formal_charge=Chem.GetFormalCharge(mol),
        total_atoms=explicit.GetNumAtoms(),
        valence_electrons=Descriptors.NumValenceElectrons(mol),
    )
    expected = dict(
        heavy_atoms=heavy_atoms,
        formal_charge=formal_charge,
        total_atoms=total_atoms,
        valence_electrons=valence_electrons,
    )
    if formula is not None:
        expected["formula"] = _format(_counts(formula))
    checks = {k: actual[k] == v for k, v in expected.items() if v is not None}
    if mw is not None:
        checks["mw"] = abs(actual["mw"] - _number(mw)) <= _number(tolerance)
    return dict(
        canonical=Chem.MolToSmiles(mol),
        **actual,
        exact_mass=rdMolDescriptors.CalcExactMolWt(mol),
        radical_electrons=Descriptors.NumRadicalElectrons(mol),
        checks=checks,
        passed=all(checks.values()),
    )


def check_balance(reactants, products, *, isotope_aware=False):
    """Check two lists of SMILES or (SMILES, positive coefficient) pairs.

    Deltas = products minus reactants, including H and net charge. By default
    isotopes count toward their element. With isotope_aware=True, explicit
    labels such as [2H] and [13C] count separately from unlabeled H and C.
    This checks totals, not label positions or atom maps.
    """
    if not isinstance(isotope_aware, bool):
        raise ValueError("isotope_aware must be True or False.")

    def total(items):
        if not isinstance(items, (list, tuple)) or not items:
            raise ValueError("Supply a nonempty list on each side.")
        result = Counter()
        for item in items:
            smi, n = (item, 1) if isinstance(item, str) else item
            if type(n) != int or n < 1:
                raise ValueError("Coefficients must be positive integers.")
            mol = Chem.AddHs(_parse_smiles(smi))
            for atom in mol.GetAtoms():
                key = atom.GetSymbol()
                if isotope_aware and atom.GetIsotope():
                    key = f"[{atom.GetIsotope()}{key}]"
                result[key] += n
            result["charge"] += n * Chem.GetFormalCharge(mol)
        return result

    left, right = total(reactants), total(products)
    delta = {k: right[k] - left[k] for k in sorted(left.keys() | right.keys()) if left[k] != right[k]}
    return dict(balanced=not delta, delta=delta, reactants=dict(left), products=dict(right))


def balance_reaction(reactants, products):
    """Find smallest positive integer coefficients for lists of SMILES. Include all species. Reject incomplete or non-unique equations; check elements and net charge."""
    if not all(
        isinstance(side, (list, tuple)) and side and all(isinstance(x, str) for x in side)
        for side in (reactants, products)
    ):
        raise ValueError("Supply two nonempty lists of SMILES, without coefficients.")
    species = [*reactants, *products]
    if len(species) > 48:
        raise ValueError("Use at most 48 species.")
    columns = []
    for i, s in enumerate(species):
        m = Chem.AddHs(_parse_smiles(s))
        col = Counter(a.GetSymbol() for a in m.GetAtoms())
        col["charge"] = Chem.GetFormalCharge(m)
        columns.append({k: (v if i < len(reactants) else -v) for k, v in col.items()})
    # Exact Gauss-Jordan elimination on the element and charge conservation rows.
    matrix = [[Fraction(c.get(k, 0)) for c in columns] for k in sorted(set().union(*columns))]
    pivots = []
    for j in range(len(species)):
        i = len(pivots)
        pivot = next((r for r in range(i, len(matrix)) if matrix[r][j]), None)
        if pivot is None:
            continue
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        matrix[i] = [v / matrix[i][j] for v in matrix[i]]
        for r, row in enumerate(matrix):
            if r != i and row[j]:
                matrix[r] = [v - row[j] * w for v, w in zip(row, matrix[i])]
        pivots.append(j)
    free = set(range(len(species))) - set(pivots)
    if len(free) != 1:
        raise ValueError("Equation is incomplete or underdetermined. Supply one independent reaction.")
    j = free.pop()
    coeff = [Fraction(1)] * len(species)
    for i, k in enumerate(pivots):
        coeff[k] = -matrix[i][j]
    if min(coeff) <= 0:
        raise ValueError("No solution uses every species on its stated side.")
    factor = lcm(*(x.denominator for x in coeff))
    terms = [(s, int(x * factor)) for s, x in zip(species, coeff)]
    lhs, rhs = terms[: len(reactants)], terms[len(reactants) :]
    return dict(reactants=lhs, products=rhs, balanced=check_balance(lhs, rhs)["balanced"])
