"""Thermodynamic cycles, competing rate constants and optional local xTB energies."""

import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from .acidity import pka_estimate

_R = 0.00831446261815324  # kJ mol−1 K−1


def _thermo(temp_c, *, acid=None, conjugate=None, products=None, barriers=None, solvent=""):
    kelvin = float(temp_c) + 273.15
    if not 0 < kelvin <= 3000:
        raise ValueError("Enter a temperature above absolute zero and up to 3000 K.")
    scale = _R * kelvin * math.log(10)
    if not scale:
        raise ValueError("Temperature too close to absolute zero.")
    result = dict(kelvin=kelvin, medium=solvent or "unspecified", comparisons=[])

    def pair(label, values):
        if values is None or len(values) != 2 or not all(math.isfinite(x) and abs(x) <= 10000 for x in values):
            raise ValueError(f"Enter two finite values for {label} (A then B).")
        return values

    def compare(name, delta):
        log_ratio = -delta / scale
        result["comparisons"].append(dict(measure=name, delta_kj_mol=delta, log10_A_over_B=log_ratio,
                                          ratio=10**log_ratio if abs(log_ratio) < 300 else None,
                                          larger="equal" if delta == 0 else "A" if delta < 0 else "B"))

    if acid is not None or conjugate is not None:
        a, b = pair("acid and conjugate-acid pKa", [acid, conjugate] if None not in (acid, conjugate) else None)
        result["transfer"] = dict(log10_K=b-a, delta_g=(a-b)*scale,
                                  direction="balanced" if a == b else "products" if b > a else "reactants")
    if products is not None:
        a, b = pair("product free energies", products)
        compare("equilibrium activities", a-b)
    if barriers is not None:
        a, b = pair("activation free energies", barriers)
        if min(a, b) < 0:
            raise ValueError("Use nonnegative barriers from the same reactants.")
        if products is not None and (a < products[0] or b < products[1]):
            raise ValueError("A barrier lies below its product. Check the common reactant zero.")
        compare("initial rate constants", a-b)
    if not result["comparisons"] and "transfer" not in result:
        raise ValueError("Supply a pKa pair, product energies or activation energies.")
    result["note"] = ("Use one solvent, temperature and standard state. Rates assume parallel paths of equal "
                      "molecularity and transmission factors. Equilibrium requires reversibility. "
                      "No yield, solvent correction or time to equilibrium is inferred.")
    return result


def _transfer_ranges(m):
    """Donor and nitrogen acceptor on distinct input components; class ranges only."""
    parts = {i: j for j, frag in enumerate(Chem.GetMolFrags(m)) for i in frag}
    if len(set(parts.values())) < 2:
        return []
    sites = list(pka_estimate(m).itertuples())
    rows = []
    for a in sites:
        for b in sites:
            if a.role == "acid" and b.role == "base" and parts[a.atom] != parts[b.atom]:
                lo, hi = b.low-a.high, b.high-a.low
                rows.append(dict(acid=a.atom, base=b.atom, log10_K_range=[lo, hi],
                                 trend="products" if lo > 0 else "reactants" if hi < 0 else "overlap"))
    return rows


def _xtb(m):
    """One isolated conformer, GFN2 single point. Never use electronic energy as ΔG."""
    exe = shutil.which("xtb")
    if not exe:
        raise ValueError("xTB is not on PATH. The other calculations run without it.")
    if (len(Chem.GetMolFrags(m)) != 1 or not 1 <= m.GetNumAtoms() <= 40
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in m.GetAtoms())
            or any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(m))):
        raise ValueError("Use one fully stereo-specified closed-shell molecule, no isotope labels, up to 40 atoms.")
    model = Chem.AddHs(m)
    if AllChem.EmbedMolecule(model, randomSeed=45048) != 0:
        raise ValueError("Could not embed a conformer.")
    with tempfile.TemporaryDirectory() as folder:
        Chem.MolToXYZFile(model, str(Path(folder) / "model.xyz"))
        try:
            run = subprocess.run([exe, "model.xyz", "--gfn", "2", "--sp", "--chrg",
                                  str(Chem.GetFormalCharge(m)), "--uhf", "0"], cwd=folder,
                                 timeout=45, capture_output=True, text=True, errors="replace")
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise ValueError("Local xTB could not finish within the calculation limits.") from exc
    found = re.findall(r"TOTAL ENERGY\s+([-+0-9.eE]+)\s+Eh", run.stdout)
    if run.returncode or not found or not math.isfinite(float(found[-1])):
        raise ValueError("No usable GFN2-xTB energy. Check your local installation.")
    return dict(energy_Eh=float(found[-1]), geometry=Chem.MolToXYZBlock(model),
                note="Single gas-phase GFN2-xTB energy on one embedded geometry. Not a free energy or barrier.")
