from rdkit import Chem
from rdkit.Chem import Descriptors
from collections.abc import Mapping
from math import isfinite
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .core import _mol_label, _require_module, molecule
from .planning import _syn_size
from .analysis import atom_economy
from .reactions import reaction_yield


def _lab_number(value, label):
    """Convert a measurement to a finite float, with a useful error."""
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be a finite number.")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{label} must be a finite number.") from None
    if not isfinite(number):
        raise ValueError(f"{label} must be a finite number.")
    return number


def nmr_report(peaks, frequency=400, solvent="CDCl3"):
    """Format measured proton-NMR data. Returns (table, report_line).

    Each entry is a dict with ppm (number or two endpoints), multiplicity
    (e.g. "s", "d", "dd", or "m"), and integration (relative proton count).
    Assignment and note are optional. Supply measured J in Hz as j (a number
    or list), or actual component positions as lines (a list of ppm values).
    If ppm is omitted, lines gives a centre for simple patterns and the
    observed span for an unresolved multiplet. No proton counts are inferred.
    """
    import pandas as pd

    mhz = _lab_number(frequency, "Spectrometer frequency (MHz)")
    if mhz <= 0:
        raise ValueError("Spectrometer frequency must be positive.")
    simple = {"d": 2, "t": 3, "q": 4, "quint": 5, "sext": 6, "sept": 7}
    aliases = {
        "singlet": "s",
        "doublet": "d",
        "triplet": "t",
        "quartet": "q",
        "multiplet": "m",
        "broad singlet": "br s",
    }
    rows = []
    for i, peak in enumerate(peaks, 1):
        if not isinstance(peak, Mapping):
            raise ValueError(f"Peak {i}: use a dict of measured values.")
        mult = str(peak.get("multiplicity") or "").strip().lower()
        mult = aliases.get(mult, mult)
        raw_lines = peak.get("lines")
        lines = (
            sorted(_lab_number(x, f"Peak {i} line position") for x in raw_lines)
            if raw_lines is not None
            else []
        )
        if len(set(lines)) != len(lines):
            raise ValueError(f"Peak {i}: component lines must be distinct.")
        raw_shift = peak.get("ppm")
        if raw_shift is None:
            if not lines:
                raise ValueError(f"Peak {i}: supply ppm or measured component lines.")
            raw_shift = (
                (lines[0], lines[-1])
                if mult in ("", "m", "br m") and len(lines) > 1
                else (lines[0] + lines[-1]) / 2
            )
        if isinstance(raw_shift, (tuple, list, np.ndarray)):
            if len(raw_shift) != 2:
                raise ValueError(f"Peak {i}: a ppm span needs exactly two endpoints.")
            low, high = sorted(_lab_number(x, f"Peak {i} shift") for x in raw_shift)
        else:
            low = high = _lab_number(raw_shift, f"Peak {i} shift")
        shift = f"{high:.2f}" if high == low else f"{high:.2f}–{low:.2f}"

        count = peak.get("integration")
        if count is not None:
            count = _lab_number(count, f"Peak {i} integration")
            if count <= 0:
                raise ValueError(f"Peak {i}: integration must be positive.")
        assignment = str(peak.get("assignment") or "").strip()
        notes = [str(peak["note"])] if peak.get("note") else []
        j = []
        manual = peak.get("j")
        if manual is not None:
            js = manual if isinstance(manual, (tuple, list, np.ndarray)) else [manual]
            j = [_lab_number(x, f"Peak {i} coupling (Hz)") for x in js]
            if not j or min(j) <= 0:
                raise ValueError(f"Peak {i}: coupling constants must be positive.")
        elif len(lines) > 1:
            if len(lines) == simple.get(mult):
                gaps = [(b - a) * mhz for a, b in zip(lines, lines[1:])]
                average = sum(gaps) / len(gaps)
                if max(abs(gap - average) for gap in gaps) <= max(0.2, 0.1 * average):
                    j = [average]
                else:
                    notes.append("Uneven line spacing; J not estimated.")
            else:
                notes.append("J not estimated from these lines; enter measured J if known.")
        j = sorted(j, reverse=True)
        j_text = ", ".join(f"{value:.1f}" for value in j)
        detail = [
            x
            for x in [
                mult,
                f"J = {j_text} Hz" if j else "",
                f"{count:g}H" if count is not None else "",
                assignment,
            ]
            if x
        ]
        signal = shift + (f" ({', '.join(detail)})" if detail else "")
        row = {
            "δ (ppm)": shift,
            "Multiplicity": mult,
            "Integration (H)": count,
            "J (Hz)": j_text,
            "Assignment": assignment,
            "Notes": " ".join(notes),
        }
        rows.append((high, row, signal))
    if not rows:
        raise ValueError("Supply at least one measured peak.")
    rows.sort(key=lambda item: item[0], reverse=True)
    table = pd.DataFrame([row for _, row, _ in rows])
    header = f"¹H NMR ({mhz:g} MHz" + (f", {solvent}" if solvent else "") + ") δ "
    return table, header + ", ".join(signal for _, _, signal in rows) + "."


def tlc_plate(lanes, solvent_front, units="cm", *, show=True):
    """Draw a TLC plate and return (spot_table, figure).

    lanes maps lane names to spot distances (e.g. {"Product": [1.2, None]}).
    All distances are from the baseline and use the same units. Use None
    for an unclear spot, [] for no visible spots, or a dict such as
    {"distance": 1.2, "note": "faint"} for a measurable but qualified spot.
    """
    pd = _require_module("pandas", "%pip install pandas")

    front = _lab_number(solvent_front, "Solvent-front distance")
    if front <= 0:
        raise ValueError("Solvent-front distance from the baseline must be positive.")
    if not isinstance(lanes, Mapping) or not lanes:
        raise ValueError("Use a nonempty dict of lane names and spot lists.")

    rows, drawn = [], []
    col = f"Distance ({units})"
    for lane_num, (name, observations) in enumerate(lanes.items(), 1):
        if isinstance(observations, (str, bytes, Mapping)):
            raise ValueError(f"{name}: use a list of spot distances or None entries.")
        try:
            observations = list(observations)
        except TypeError:
            raise ValueError(f"{name}: use a list of spot distances or None entries.") from None
        if not observations:
            rows.append({"Lane": name, "Spot": None, col: None, "Rf": None, "Notes": "No visible spots"})
        for spot_number, entry in enumerate(observations, 1):
            if isinstance(entry, Mapping):
                distance = entry.get("distance")
                note = str(entry.get("note") or "")
            else:
                distance, note = entry, ""
            if distance is None:
                rf = None
                note = note or "Unclear spot; not measured"
            else:
                distance = _lab_number(distance, f"{name}, spot {spot_number} distance")
                if not 0 <= distance <= front:
                    raise ValueError(
                        f"{name}, spot {spot_number}: distance must be between 0 (baseline) "
                        "and the solvent front."
                    )
                rf = distance / front
                drawn.append((lane_num, spot_number, distance, rf))
                if distance == 0 and not note:
                    note = "At baseline"
                elif distance == front and not note:
                    note = "At solvent front"
            rows.append({"Lane": name, "Spot": spot_number, col: distance, "Rf": rf, "Notes": note})

    fig, ax = plt.subplots(figsize=(max(5.0, 1.3 * len(lanes) + 1.0), 5))
    ax.axhline(0, color="0.35", label="Baseline")
    ax.axhline(front, color="tab:blue", linestyle="--", label="Solvent front")
    for x, spot, y, rf in drawn:
        ax.scatter(x, y, s=95, c="tab:purple", alpha=0.65)
        ax.annotate(f"{spot}: {rf:.2f}", (x, y), xytext=(7, 5), textcoords="offset points")
    for i, name in enumerate(lanes, 1):
        group = [row for row in rows if row["Lane"] == name]
        status = (
            "No visible spots"
            if group[0]["Spot"] is None
            else "Unclear spot(s)" if any(row["Rf"] is None for row in group) else ""
        )
        if status:
            ax.text(i, -0.035 * front, status, ha="center", va="top", fontsize=8)
    ax.set(
        xlim=(0.5, len(lanes) + 0.75),
        ylim=(-0.11 * front, 1.22 * front),
        xticks=range(1, len(lanes) + 1),
        xticklabels=[str(name) for name in lanes],
        ylabel=f"Distance above baseline ({units})",
        title="TLC plate (labels show spot #: Rf)",
    )
    ax.legend(loc="upper right", fontsize="small")
    fig.tight_layout()
    if show:
        plt.show()
    table = pd.DataFrame(rows)
    table["Spot"] = table["Spot"].astype("Int64")
    return table, fig


def ir_compare(bands, proposed, *, absent=None):
    """Compare measured IR bands with approximate regions for a proposed structure.

    Pass wavenumbers in cm⁻¹, or dicts with cm1 and an optional note. The
    proposed structure is SMILES, an RDKit molecule, or a PubChem name.
    Returns tables under 'consistent', 'not_observed', 'unassigned' and
    'conflicts' for explicitly absent features and a 'note' explaining the
    limits. Unlisted peaks are not treated as measured absences.
    """
    pd = _require_module("pandas", "%pip install pandas")

    # Deliberately broad teaching windows; see the reference in the notebook.
    regions = [
        ("Alcohol/phenol O–H", "[OX2H][#6;!$(C=O)]", 3200, 3650),
        ("Carboxylic acid O–H", "[CX3](=O)[OX2H]", 2500, 3300),
        ("Carboxylic acid C=O", "[CX3](=O)[OX2H]", 1680, 1760),
        ("Ester C=O", "[CX3;!r3;!r4;!$(C(=O)O[CX3]=O)](=O)[OX2][#6]", 1710, 1780),
        ("Strained lactone C=O", "[CX3;r3,r4](=O)@[OX2][#6]", 1800, 1900),
        ("Amide C=O", "[CX3](=O)[NX3]", 1630, 1700),
        ("Amide N–H", "[CX3](=O)[NX3;!H0]", 3100, 3500),
        ("Aldehyde C=O", "[$([CX3H1](=O)[#6]),$([CX3H2]=O)]", 1690, 1750),
        ("Aldehyde C–H", "[$([CX3H1](=O)[#6]),$([CX3H2]=O)]", 2700, 2850),
        ("Ketone C=O", "[#6][CX3;!r3;!r4](=O)[#6]", 1680, 1750),
        ("Strained cyclic ketone C=O", "[#6][CX3;r3,r4](=O)[#6]", 1760, 1880),
        ("Amine N–H", "[NX3;+0;!H0;!$([N][CX3](=O))]", 3250, 3500),
        ("Nitrile C≡N", "[CX2]#[NX1]", 2210, 2270),
        ("Alkyne C≡C", "[CX2]#[CX2]", 2100, 2260),
        ("Terminal alkyne ≡C–H", "[CX2H]#[CX2]", 3260, 3340),
        ("Alkene C=C", "[CX3]=[CX3]", 1620, 1680),
        ("Aromatic ring stretch", "a", 1450, 1610),
        ("Aromatic / alkene =C–H", "[$([c;!H0]),$([CX3;!H0]=[CX3])]", 3000, 3100),
        ("sp³ C–H", "[CX4;!H0]", 2850, 2960),
        ("C–O stretch", "[#6][OX2]", 1000, 1300),
    ]
    mol = molecule(proposed)
    observed = []
    for i, band in enumerate(bands, 1):
        raw = band.get("cm1") if isinstance(band, Mapping) else band
        value = _lab_number(raw, f"Band {i} wavenumber")
        if value <= 0:
            raise ValueError(f"Band {i}: wavenumber must be positive (cm⁻¹).")
        note = str(band.get("note") or "") if isinstance(band, Mapping) else ""
        observed.append((value, note))
    if not observed and not absent:
        raise ValueError("Supply at least one measured IR band.")
    expected, sites = [], {}
    for name, smarts, low, high in regions:
        hits = mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
        if hits:
            expected.append((name, low, high))
            sites[name] = tuple(sorted({i for hit in hits for i in hit}))
    # Illustrative overlapping windows for a single carbonyl. Keep the broad
    # class window for multiple carbonyls where sites may differ.
    carbonyls = mol.GetSubstructMatches(Chem.MolFromSmarts("C=O"))
    if len(carbonyls) == 1:
        windows = {}
        if mol.HasSubstructMatch(Chem.MolFromSmarts("O=C1O[#6]~[#6]~[#6]1")):
            # Conjugation lowers the stretch; a vinyl group on O competes for donation.
            shift = -20 if mol.HasSubstructMatch(Chem.MolFromSmarts("O=C-C=C")) else 0
            if mol.HasSubstructMatch(Chem.MolFromSmarts("O=C-O-C=C")):
                shift += 20
            windows["Ester C=O"] = (1750 + shift, 1790 + shift)
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4]C(=O)[CX4]")):
            center = mol.GetAtomWithIdx(carbonyls[0][0])
            halogens = [a.GetSymbol() for alpha in center.GetNeighbors() for a in alpha.GetNeighbors()
                        if a.GetSymbol() in ("F", "Cl")]
            if 1 <= len(halogens) <= 2:
                shift = 20 * halogens.count("F") + 10 * halogens.count("Cl")
                windows["Ketone C=O"] = (1680 + shift, 1750 + shift)
        expected = [(name, *windows.get(name, (lo, hi))) for name, lo, hi in expected]
    counts = {i: 0 for i in range(len(observed))}
    rows, missing = [], []
    for name, low, high in expected:
        region = f"{low}–{high}"
        matches = [i for i, (value, _) in enumerate(observed) if low <= value <= high]
        if not matches:
            missing.append((name, region))
        for i in matches:
            counts[i] += 1
            rows.append((name, region, i))
    consistent = [
        (
            name,
            region,
            observed[i][0],
            observed[i][1],
            "Overlaps other expected regions" if counts[i] > 1 else "",
        )
        for name, region, i in rows
    ]
    from ._ir_evidence import _ir_absences

    return {
        "conflicts": _ir_absences(mol, [] if absent is None else absent),
        "sites": sites,
        "consistent": pd.DataFrame(
            consistent,
            columns=["Possible assignment", "Region (cm⁻¹)", "Observed (cm⁻¹)", "Input note", "Caution"],
        ),
        "not_observed": pd.DataFrame(missing, columns=["Expected band", "Region (cm⁻¹)"]),
        "unassigned": pd.DataFrame(
            [band for i, band in enumerate(observed) if not counts[i]],
            columns=["Observed (cm⁻¹)", "Input note"],
        ),
        "note": (
            "Ranges overlap and vary with the sample. A match is not proof, an unlisted "
            "band is not proof of an impurity, and a missing match only means no entered "
            "peak fell in that range. Confirm with band shape, intensity and other data."
        ),
    }


def _nonneg(x):
    x = _lab_number(x, "measurement")
    if x < 0:
        raise ValueError("Expected a nonnegative measurement")
    return x


def reaction_table(reactants, product, product_coefficient=1, actual_mass=None):
    """Return a stoichiometry table and yield summary. Rows are (molecule, mass_g, coefficient)."""
    from .stereochemistry import _positive

    reactants = list(reactants)
    result = reaction_yield(reactants, product, product_coefficient, actual_mass, return_details=True)
    extent = _positive(result["product_moles"]) / product_coefficient
    rows = []
    for s, g, k in reactants:
        mw = Descriptors.MolWt(molecule(s))
        mol = g / mw
        rows.append(
            (_mol_label(s), mw, g, 1000 * mol, k, mol / extent, np.isclose(mol / k, extent, atol=0))
        )
    return (
        pd.DataFrame(
            rows,
            columns=["input", "MW", "g", "mmol", "coefficient", "equivalents_per_extent", "limiting"],
        ),
        result,
    )


def overall_yield(yields, *, show=True):
    """Multiply step percentages and optionally plot cumulative yield. Returns final percent."""
    y = np.array([_nonneg(v) for v in yields])
    if not len(y) or np.any(y > 100):
        raise ValueError("Enter step yields in 0–100")
    remaining = 100 * np.cumprod(np.r_[1.0, y / 100])
    if show:
        plt.figure(figsize=(7, 3))
        plt.plot(remaining, "o-", color="#007d76")
        plt.xticks(range(len(remaining)))
        plt.xlabel("Step")
        plt.ylabel("Cumulative yield (%)")
        plt.ylim(0, 105)
        plt.show()
    return float(remaining[-1])


def purity_correction(pure_g, purity_pct):
    """Grams of impure sample needed for a specified pure mass."""
    from .stereochemistry import _positive

    if _positive(purity_pct) > 100:
        raise ValueError("Purity cannot exceed 100")
    return _nonneg(pure_g) * 100 / purity_pct


def solution_calculator(name, *, mass_g=None, volume_mL=None, molarity=None):
    """Supply exactly two of mass in grams, final volume in mL and molarity; return all three."""
    from .stereochemistry import _positive

    g, v, c = [None if x is None else _positive(x) for x in (mass_g, volume_mL, molarity)]
    if [g, v, c].count(None) != 1:
        raise ValueError("Supply two quantities")
    mw = Descriptors.MolWt(molecule(name))
    return dict(
        mass_g=g or v * c * mw / 1000,
        volume_mL=v or 1000 * g / (mw * c),
        molarity=c or 1000 * g / (mw * v),
    )


def optical_rotation(specific_rotation, path_dm, concentration_g_ml):
    """Calculate signed rotation in degrees from specific rotation, path in dm and concentration in g/mL.

    Use the same solvent, temperature and wavelength as the reference. The
    linear concentration model returns the full angle, without wrapping.
    """
    rotation = _lab_number(specific_rotation, "specific rotation")
    path = _lab_number(path_dm, "path length")
    concentration = _lab_number(concentration_g_ml, "concentration")
    if path <= 0 or concentration < 0:
        raise ValueError("Use a positive path length and a nonnegative concentration.")
    return rotation * path * concentration


def dilution(stock_M, final_M, final_mL):
    """Return stock aliquot and final volume in mL using C1V1 = C2V2."""
    from .stereochemistry import _positive

    v = _positive(final_mL) * _positive(final_M) / _positive(stock_M)
    if v > final_mL:
        raise ValueError("Final concentration exceeds stock")
    return dict(stock_mL=v, make_up_to_mL=final_mL)


def recovery(initial_g, recovered_g):
    """Return percent mass recovery; values above 100 may indicate retained impurities."""
    from .stereochemistry import _positive

    return 100 * _nonneg(recovered_g) / _positive(initial_g)


def extraction_efficiency(K, aqueous_mL, organic_mL, n=1):
    """Percent extracted for K = Corg/Caq using total organic volume divided among n equal fresh portions."""
    from .stereochemistry import _positive

    n = _syn_size(n, "n", 1)
    return 100 * (1 - (1 + _nonneg(K) * _positive(organic_mL) / n / _positive(aqueous_mL)) ** (-n))


def chromatography_resolution(t1, t2, width1, width2):
    """Resolution using retention times and full baseline widths, all in the same units."""
    from .stereochemistry import _positive

    return 2 * abs(_nonneg(t2) - _nonneg(t1)) / (_positive(width1) + _positive(width2))


def calibration_curve(x, y, *, show=True):
    """Fit ordinary least squares for at least three standards. Return slope, intercept, standard errors and R squared."""
    from scipy.stats import linregress

    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim != 1 or y.shape != x.shape or len(x) < 3 or not np.isfinite([x, y]).all():
        raise ValueError("Supply paired finite standards")
    fit = linregress(x, y)
    if show:
        xs = np.sort(x)
        plt.figure(figsize=(6, 3))
        plt.scatter(x, y)
        plt.plot(xs, fit.intercept + fit.slope * xs, color="#007d76")
        plt.xlabel("Concentration")
        plt.ylabel("Response")
        plt.show()
    return dict(
        slope=fit.slope,
        intercept=fit.intercept,
        slope_se=fit.stderr,
        intercept_se=fit.intercept_stderr,
        r_squared=fit.rvalue**2,
    )


def green_chemistry(reactants, product, actual_g, auxiliary_g=0, coefficient=1):
    """Reactant rows: (molecule, g, coefficient). Include solvents and other nonreactant input mass in auxiliary_g. Assume no recycling."""
    from .stereochemistry import _positive

    reactants = list(reactants)
    total = sum(_positive(g) for s, g, k in reactants)
    pmi = (total + _nonneg(auxiliary_g)) / _positive(actual_g)
    if actual_g > total:
        raise ValueError("Product exceeds reactant input mass; check inventory")
    economy = atom_economy([(s, k) for s, g, k in reactants], product, coefficient)
    return dict(atom_economy_pct=economy, PMI=pmi, E_factor=pmi - 1, RME_pct=actual_g / total * 100)


def uncertainty(function, values, errors):
    """First-order propagation of independent standard uncertainties using central finite differences."""
    x = np.asarray(values, float)
    u = np.array([_nonneg(v) for v in errors])
    if x.shape != u.shape or x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Pair each value with a finite uncertainty")
    effects = []
    for i, sd in enumerate(u):
        h = 1e-5 * (abs(x[i]) or 1)
        delta = np.eye(len(x))[i] * h
        effects.append(sd * (function(*(x + delta)) - function(*(x - delta))) / (2 * h))
    return dict(value=function(*x), standard_uncertainty=np.linalg.norm(effects), contributions=effects)
