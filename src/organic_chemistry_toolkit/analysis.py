from rdkit.Chem import AllChem
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Draw
from numbers import Integral, Real
from math import comb, isfinite
from IPython.display import display
import numpy as np
from ._plots import _show, _subplots
import random
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import rdMolTransforms
from .core import (
    _embed_3d,
    _mol_label,
    _require_fmcs,
    _require_module,
    _safe_gasteiger,
    _validate_dihedral_atoms,
    molecule,
)
from .quantum import quantum_molecule


def vibrational_frequencies(name, basis="sto-3g", optimize=False):
    """Compute harmonic vibrational frequencies (cm⁻¹) at RHF level using PySCF."""
    scf = _require_module("pyscf.scf", "%pip install pyscf")
    thermo = _require_module("pyscf.hessian.thermo", "%pip install pyscf")

    mol, qm = quantum_molecule(name, basis)
    mf = scf.RHF(qm).run()
    if not mf.converged:
        raise ValueError("SCF did not converge.")

    if optimize:
        try:
            from pyscf.geomopt.geometric_solver import optimize as geom_optimize

            qm = geom_optimize(mf)
            mf = scf.RHF(qm).run()
            if not mf.converged:
                raise ValueError("SCF did not converge after geometry optimization.")
        except ImportError:
            print("Note: geomeTRIC not installed; computing Hessian at MMFF94 geometry.")
    else:
        print("Note: frequencies computed at MMFF94 geometry (pass optimize=True for QM optimization).")

    hessian = mf.Hessian().kernel()
    result = thermo.harmonic_analysis(qm, hessian)
    frequencies = result["freq_wavenumber"]

    print("Vibrational frequencies (cm^-1):")
    for i, frequency in enumerate(frequencies, 1):
        print(f"Mode {i}: {frequency:.2f}")

    return frequencies


def organic_quiz(n=10, *, interactive=True, seed=None):
    """Run an interactive offline organic chemistry quiz."""
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
        raise ValueError("Number of questions n must be an integer >= 1.")

    compounds = [
        ("Ethanol", "CCO"),
        ("Acetone", "CC(=O)C"),
        ("Benzene", "c1ccccc1"),
        ("Toluene", "Cc1ccccc1"),
        ("Cyclohexane", "C1CCCCC1"),
        ("Acetic acid", "CC(=O)O"),
        ("Aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
        ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        ("L-Alanine", "C[C@H](N)C(=O)O"),
        ("Phenol", "Oc1ccccc1"),
        ("Naphthalene", "c1ccc2ccccc2c1"),
        ("Acetophenone", "CC(=O)c1ccccc1"),
        ("Ethyl acetate", "CCOC(=O)C"),
    ]

    score = 0
    records = []
    rng = random.Random(seed)
    for i in range(n):
        name, smiles = rng.choice(compounds)
        mol = molecule(smiles)

        ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
        carbon_classes = {ranks[a.GetIdx()] for a in mol.GetAtoms() if a.GetSymbol() == "C"}

        questions = [
            ("How many aromatic rings?", rdMolDescriptors.CalcNumAromaticRings(mol)),
            ("How many hydrogen bond donors?", Descriptors.NumHDonors(mol)),
            ("How many hydrogen bond acceptors?", Descriptors.NumHAcceptors(mol)),
            (
                "How many sp3 carbon atoms?",
                sum(
                    a.GetSymbol() == "C" and a.GetHybridization() == Chem.HybridizationType.SP3
                    for a in mol.GetAtoms()
                ),
            ),
            (
                "How many potential tetrahedral stereocentres?",
                len(Chem.FindMolChiralCenters(mol, includeUnassigned=True)),
            ),
            ("How many carbon symmetry environments?", len(carbon_classes)),
        ]

        question, answer = rng.choice(questions)
        if not interactive:
            possible = list(range(max(0, answer - 3), answer + 4))
            possible.remove(answer)
            choices = [str(v) for v in [answer] + rng.sample(possible, 3)]
            rng.shuffle(choices)
            records.append(
                dict(
                    question=question,
                    choices=choices,
                    answer=str(answer),
                    explanation=name,
                    structure=smiles,
                )
            )
            continue
        print(f"\nQuestion {i + 1}/{n}")
        display(Draw.MolToImage(mol, size=(350, 250)))
        print(question)

        response = input("Your answer: ").strip()
        if response == str(answer):
            print("Correct!")
            score += 1
        else:
            print("Incorrect. Correct answer:", answer)
        print("Compound:", name)

    if not interactive:
        import pandas as pd

        return pd.DataFrame(records)
    print(f"\nFinal score: {score}/{n} ({100 * score / n:.1f}%)")


def arrhenius(Ea, A=1e13, Tmin=250, Tmax=500):
    """Plot rate constant k vs temperature using the Arrhenius equation (Ea in kJ/mol)."""
    if not (np.isfinite(Ea) and np.isfinite(A) and np.isfinite(Tmin) and np.isfinite(Tmax)):
        raise ValueError("All parameters must be finite numbers.")
    if A <= 0 or Tmin <= 0 or Tmax <= Tmin:
        raise ValueError("Require A > 0 and 0 < Tmin < Tmax.")

    R = 8.314
    T = np.linspace(Tmin, Tmax, 200)
    k = A * np.exp(-(Ea * 1000) / (R * T))

    fig, ax = _subplots()
    ax.semilogy(T, k)
    ax.set(xlabel="Temperature (K)", ylabel="Rate constant", title="Arrhenius equation")
    ax.grid()
    _show(fig)


def reaction_enthalpy(broken, formed):
    """Estimate reaction enthalpy (kJ/mol) from lists of broken and formed bond energies."""
    H = sum(broken) - sum(formed)
    print("Reaction enthalpy:", H, "kJ/mol")
    if H < 0:
        print("Exothermic")
    elif H > 0:
        print("Endothermic")
    else:
        print("Thermoneutral")
    return H


def common_structure(name1, name2):
    """Find and highlight the maximum common substructure (MCS) of two molecules."""
    mol1 = molecule(name1)
    mol2 = molecule(name2)

    result = _require_fmcs().FindMCS(
        [mol1, mol2],
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=10,
    )

    print("Common atoms:", result.numAtoms)
    print("Common bonds:", result.numBonds)

    if result.numAtoms == 0 or not result.smartsString:
        print("No common substructure found.")
        return Draw.MolsToGridImage(
            [mol1, mol2],
            legends=[_mol_label(name1), _mol_label(name2)],
            subImgSize=(300, 300),
        )

    pattern = Chem.MolFromSmarts(result.smartsString)
    match1 = mol1.GetSubstructMatch(pattern)
    match2 = mol2.GetSubstructMatch(pattern)

    return Draw.MolsToGridImage(
        [mol1, mol2],
        highlightAtomLists=[match1, match2],
        legends=[_mol_label(name1), _mol_label(name2)],
        subImgSize=(300, 300),
    )


def rotatable_bonds(name):
    """Identify and highlight rotatable single bonds."""
    mol = molecule(name)
    pattern = Chem.MolFromSmarts("[!$(*#*)&!D1]-!@[!$(*#*)&!D1]")
    matches = mol.GetSubstructMatches(pattern)
    bonds = [mol.GetBondBetweenAtoms(a, b).GetIdx() for a, b in matches]

    print("Potential rotatable bonds:", len(bonds))
    return Draw.MolToImage(mol, highlightBonds=bonds, size=(500, 400))


def dipole_moment(name):
    """Estimate molecular dipole moment (Debye) from Gasteiger charges on a 3D conformer."""
    mol = _embed_3d(name, optimize=True, add_hs=True)
    charges = _safe_gasteiger(mol)
    positions = mol.GetConformer().GetPositions()

    net_charge = Chem.GetFormalCharge(mol)
    if net_charge != 0:
        positions = positions - positions.mean(axis=0)
        print("Note: dipole moment of a charged species depends on coordinate origin (centered here).")

    dipole = np.sum(charges[:, None] * positions, axis=0)
    magnitude = np.linalg.norm(dipole) * 4.8032  # electron-angstrom to Debye
    print("Estimated dipole moment:", round(magnitude, 3), "D")
    return float(magnitude)


def boltzmann(energies, T=298.15):
    """Calculate and plot Boltzmann conformer populations (%) from energies in kcal/mol."""
    R = 0.001987  # kcal/mol/K
    energies = np.array(energies, dtype=float)
    if not np.isfinite(T) or T <= 0:
        raise ValueError("T must be a positive temperature in kelvin.")
    if energies.ndim != 1 or not energies.size or not np.all(np.isfinite(energies)):
        raise ValueError("Supply a nonempty list of finite energies in kcal/mol.")

    energies -= np.min(energies)
    weights = np.exp(-energies / (R * T))
    populations = weights / np.sum(weights) * 100

    for i, population in enumerate(populations, 1):
        print(f"Conformer {i}: {population:.2f}%")

    fig, ax = _subplots()
    ax.bar(range(1, len(energies) + 1), populations)
    ax.set(xlabel="Conformer", ylabel="Population (%)")
    _show(fig)


def halogen_pattern(name):
    """Plot the theoretical Cl/Br M, M+2, M+4... isotope envelope."""
    mol = molecule(name)
    n_cl = sum(a.GetSymbol() == "Cl" for a in mol.GetAtoms())
    n_br = sum(a.GetSymbol() == "Br" for a in mol.GetAtoms())
    M = Descriptors.ExactMolWt(mol)

    chlorine = [comb(n_cl, i) * 0.7576 ** (n_cl - i) * 0.2424**i for i in range(n_cl + 1)]
    bromine = [comb(n_br, i) * 0.5069 ** (n_br - i) * 0.4931**i for i in range(n_br + 1)]

    intensity = np.convolve(chlorine, bromine)
    intensity = intensity / max(intensity) * 100
    masses = M + 2 * np.arange(len(intensity))

    fig, ax = _subplots()
    ax.stem(masses, intensity)
    ax.set(xlabel="Approximate m/z", ylabel="Relative intensity (%)", title=_mol_label(name), ylim=(0, 110))
    _show(fig)


def _ei_fragments(mol):
    """Formal single cleavages with all original H counts retained, not intensities."""
    import pandas as pd

    columns = ["nominal_mz", "ion", "radical_loss", "pathway", "cut"]
    rows = {}
    if len(Chem.GetMolFrags(mol)) != 1 or any(
        a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
        or a.GetAtomicNum() not in (1, 6, 7, 8, 9, 17, 35, 53) for a in mol.GetAtoms()
    ):
        return pd.DataFrame(columns=columns)
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        left, right = bond.GetBeginAtom(), bond.GetEndAtom()
        for center, lost in ((left, right), (right, left)):
            if (center.GetAtomicNum() != 6 or center.GetIsAromatic()
                    or lost.GetAtomicNum() not in (6, 17, 35, 53)):
                continue
            i, j = center.GetIdx(), lost.GetIdx()
            donors = [a for a in center.GetNeighbors() if a.GetAtomicNum() in (7, 8)
                      and not a.GetIsAromatic()]
            carbonyl = any(mol.GetBondBetweenAtoms(i, a.GetIdx()).GetBondType() == Chem.BondType.DOUBLE
                           and a.GetAtomicNum() == 8 for a in donors)
            if len(donors) > 1 or (not carbonyl and center.GetHybridization() != Chem.HybridizationType.SP3):
                continue
            if lost.GetAtomicNum() != 6 and donors:
                continue
            cut = Chem.RWMol(mol)
            cut.RemoveBond(i, j)
            for atom in (center, lost):
                new = cut.GetAtomWithIdx(atom.GetIdx())
                new.SetNumExplicitHs(atom.GetTotalNumHs())
                new.SetNoImplicit(True)
                new.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            cut.GetAtomWithIdx(j).SetNumRadicalElectrons(1)
            if donors:
                donor = donors[0]
                k = donor.GetIdx()
                link = cut.GetBondBetweenAtoms(i, k)
                if not carbonyl and link.GetBondType() != Chem.BondType.SINGLE:
                    continue
                link.SetBondType(Chem.BondType.TRIPLE if carbonyl else Chem.BondType.DOUBLE)
                cut.GetAtomWithIdx(k).SetFormalCharge(1)
                label = "acylium" if carbonyl else "iminium" if donor.GetAtomicNum() == 7 else "oxonium"
            else:
                cut.GetAtomWithIdx(i).SetFormalCharge(1)
                label = "alkyl cation" if lost.GetAtomicNum() == 6 else "halogen loss"
            if Chem.SanitizeMol(cut, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
                continue
            pieces = Chem.GetMolFrags(cut, asMols=True)
            ion, radical = sorted(pieces, key=Chem.GetFormalCharge, reverse=True)
            if (Descriptors.NumRadicalElectrons(ion) or Descriptors.NumRadicalElectrons(radical) != 1
                    or ion.GetNumAtoms() + radical.GetNumAtoms() != mol.GetNumAtoms()):
                continue
            mass = sum((a.GetIsotope() or Chem.GetPeriodicTable().GetMostCommonIsotope(a.GetAtomicNum()))
                       + a.GetTotalNumHs() for a in ion.GetAtoms())
            key = Chem.MolToSmiles(ion), Chem.MolToSmiles(radical)
            rows.setdefault(key, (mass, *key, label, (i, j)))
    return pd.DataFrame(sorted(rows.values()), columns=columns)


_ION_OFFSETS = {
    "[M]+•": -0.00054858, "[M+H]+": 1.007276, "[M-H]-": -1.007276,
    "[M+Na]+": 22.989221, "[M+K]+": 38.963158, "[M+NH4]+": 18.033826,
}


def mass_spec(name, *, fragments=False):
    """Display exact mass and adducts. Set fragments=True for unranked EI single cuts and alcohol water loss."""
    mol = molecule(name)
    M = Descriptors.ExactMolWt(mol)
    print("Neutral exact mass:", round(M, 5))
    if Chem.GetFormalCharge(mol) != 0:
        print("Note: input species has nonzero formal charge.")

    ions = {ion: M + offset for ion, offset in _ION_OFFSETS.items()}
    for ion, mass in ions.items():
        print(f"{ion}: {mass:.5f}")
    if fragments:
        table = _ei_fragments(mol)
        losses = {}
        if (len(Chem.GetMolFrags(mol)) == 1 and not any(
                a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
                and mol.HasSubstructMatch(Chem.MolFromSmarts("[OH][CX4][CX4;!H0]"))):
            losses["M−18 (water)"] = sum(Chem.GetPeriodicTable().GetMostCommonIsotope(a.GetAtomicNum())
                                         + a.GetTotalNumHs() for a in mol.GetAtoms()) - 18
        return {"ions": ions, "fragments": table, "neutral_losses": losses,
                "note": "Formal EI candidates only, not base-peak predictions. Single non-ring cuts "
                        "for neutral unlabelled CHNO/halogen molecules. No rearrangement or secondary cuts."}


def conjugation(name, *, return_details=False):
    """Highlight conjugated bonds. Request details for connected sets of zero-based atom indices."""
    mol = molecule(name)
    bonds = []
    atoms = set()

    for bond in mol.GetBonds():
        if bond.GetIsConjugated():
            bonds.append(bond.GetIdx())
            atoms.add(bond.GetBeginAtomIdx())
            atoms.add(bond.GetEndAtomIdx())

    print("Conjugated bonds:", len(bonds))
    image = Draw.MolToImage(mol, highlightAtoms=list(atoms), highlightBonds=bonds, size=(500, 400))
    if not return_details:
        return image
    systems = []
    while atoms:
        pending = [min(atoms)]
        group = set()
        while pending:
            i = pending.pop()
            if i in group:
                continue
            group.add(i)
            pending.extend(b.GetOtherAtomIdx(i) for b in mol.GetAtomWithIdx(i).GetBonds()
                           if b.GetIsConjugated())
        atoms.difference_update(group)
        systems.append(sorted(group))
    return dict(image=image, systems=systems, bonds=bonds,
                note="Connected RDKit conjugated bonds; isolated double bonds are omitted. "
                     "This does not establish planarity or the extent of orbital overlap.")


def atom_indices(name):
    """Display RDKit atom indices on the 2D structure."""
    mol = molecule(name)
    for atom in mol.GetAtoms():
        atom.SetProp("atomNote", str(atom.GetIdx()))
    return Draw.MolToImage(mol, size=(500, 400))


def torsional_energy(name, a, b, c, d):
    """Compute a rigid dihedral energy scan (0–360°) around bond b-c."""
    mol = _embed_3d(name, optimize=True, add_hs=True)
    a, b, c, d = _validate_dihedral_atoms(mol, a, b, c, d)

    conf = mol.GetConformer()
    use_mmff = AllChem.MMFFHasAllMoleculeParams(mol)
    props = AllChem.MMFFGetMoleculeProperties(mol) if use_mmff else None

    angles = np.arange(0, 361, 5)
    energies = []

    for angle in angles:
        rdMolTransforms.SetDihedralDeg(conf, a, b, c, d, float(angle))
        ff = (
            AllChem.MMFFGetMoleculeForceField(mol, props)
            if use_mmff
            else AllChem.UFFGetMoleculeForceField(mol)
        )
        energies.append(ff.CalcEnergy())

    energies = np.array(energies)
    energies -= np.min(energies)

    fig, ax = _subplots()
    ax.plot(angles, energies)
    ax.set(xlabel="Dihedral angle (degrees)", ylabel="Relative energy (kcal/mol)",
           title=f"{_mol_label(name)} (rigid scan {a}-{b}-{c}-{d})", xticks=np.arange(0, 361, 60))
    ax.grid()
    _show(fig)


def conformations(name, n=50):
    """Generate conformers and plot their relative force-field energies."""
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
        raise ValueError("Number of conformers n must be an integer >= 1.")

    mol = Chem.AddHs(molecule(name))
    etkdg = getattr(AllChem, "ETKDGv3", AllChem.ETKDG)
    params = etkdg()
    params.randomSeed = 42
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=int(n), params=params)
    if not ids:
        raise ValueError(f"Could not embed conformers for {_mol_label(name)!r}.")

    if AllChem.MMFFHasAllMoleculeParams(mol):
        results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
    else:
        results = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=500)

    energies = np.array([energy for status, energy in results if status == 0])
    if len(energies) == 0:
        raise ValueError("No converged conformations.")

    print("Minimum energy:", min(energies), "kcal/mol")
    print("Maximum energy:", max(energies), "kcal/mol")
    print("Energy difference:", np.ptp(energies), "kcal/mol")

    energies -= np.min(energies)
    fig, ax = _subplots()
    ax.plot(sorted(energies), "o")
    ax.set(xlabel="Conformation", ylabel="Relative energy (kcal/mol)", title=_mol_label(name))
    ax.grid()
    _show(fig)


def fukui(name, basis="6-31+g*"):
    """Compute condensed Fukui indices (f+, f-) and dual descriptor using PySCF UHF."""
    scf = _require_module("pyscf.scf", "%pip install pyscf")
    mol, qm = quantum_molecule(name, basis)

    charges = []
    for change in [0, -1, 1]:
        system = qm.copy()
        system.charge = qm.charge + change
        system.spin = (qm.nelectron - change) % 2
        system.build()

        mf = scf.UHF(system).run()
        if not mf.converged:
            raise ValueError(f"SCF failed to converge for charge {system.charge}.")
        _, charge = mf.mulliken_pop(verbose=0)
        charges.append(np.array(charge))

    neutral, anion, cation = charges
    f_plus = neutral - anion
    f_minus = cation - neutral
    dual = f_plus - f_minus

    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        atom.SetProp("atomNote", f"{dual[i]:+.3f}")

    print("Atom | f+ | f- | Dual descriptor")
    for i, atom in enumerate(mol.GetAtoms()):
        print(f"{i:3d} {atom.GetSymbol():2s} | {f_plus[i]:+.3f} | {f_minus[i]:+.3f} | {dual[i]:+.3f}")

    return Draw.MolToImage(mol, size=(650, 450))


def chemical_reactivity(name, basis="6-31g"):
    """Compute Koopmans-theorem conceptual DFT reactivity descriptors (RHF)."""
    scf = _require_module("pyscf.scf", "%pip install pyscf")
    mol, qm = quantum_molecule(name, basis)

    mf = scf.RHF(qm).run()
    if not mf.converged:
        raise ValueError("SCF failed to converge.")

    energies = mf.mo_energy * 27.2114
    occ = np.where(mf.mo_occ > 0)[0]
    unocc = np.where(mf.mo_occ == 0)[0]
    if not len(occ) or not len(unocc):
        raise ValueError("Both occupied and virtual orbitals are required.")

    homo = energies[occ[-1]]
    lumo = energies[unocc[0]]
    I = -homo
    A = -lumo

    hardness = (I - A) / 2
    chemical_potential = -(I + A) / 2

    print("Compound:", _mol_label(name))
    print("HOMO:", round(homo, 3), "eV")
    print("LUMO:", round(lumo, 3), "eV")
    print("Hardness:", round(hardness, 3), "eV")
    if hardness > 1e-8:
        softness = 1 / (2 * hardness)
        electrophilicity = chemical_potential**2 / (2 * hardness)
        print("Softness:", round(softness, 3), "eV^-1")
        print("Electronegativity:", round(-chemical_potential, 3), "eV")
        print("Electrophilicity:", round(electrophilicity, 3), "eV")
    else:
        print("Softness/Electrophilicity undefined (zero HOMO-LUMO gap).")


def huckel(name, alpha=0, beta=-1):
    """Solve and plot the Huckel pi-molecular orbital diagram for sp2 carbons."""
    mol = molecule(name)
    atoms = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetSymbol() == "C" and a.GetHybridization() == Chem.HybridizationType.SP2
    ]
    n = len(atoms)
    if n == 0:
        raise ValueError("No suitable sp2 carbon pi system found.")
    if beta == 0:
        raise ValueError("Resonance integral beta must be nonzero.")

    H = np.eye(n, dtype=float) * alpha
    for i in range(n):
        for j in range(i + 1, n):
            if mol.GetBondBetweenAtoms(atoms[i], atoms[j]) is not None:
                H[i, j] = beta
                H[j, i] = beta

    energies, orbitals = np.linalg.eigh(H)

    # Group degenerate orbital energies so side-by-side bars do not overlap,
    # and assign electrons using Hund's rule.
    groups = []
    for energy in energies:
        if groups and abs(energy - groups[-1][0]) < 1e-6:
            groups[-1][1] += 1
        else:
            groups.append([energy, 1])

    remaining = n
    group_occupations = []
    for _, deg in groups:
        occ = [0] * deg
        for k in range(deg):
            if remaining > 0:
                occ[k] += 1
                remaining -= 1
        for k in range(deg):
            if remaining > 0:
                occ[k] += 1
                remaining -= 1
        group_occupations.append(occ)

    fig, ax = _subplots(figsize=(5.5, 7))
    for (energy, deg), occ in zip(groups, group_occupations):
        span = 0.65
        step = span / deg
        bar_w = min(0.32, step * 0.72)
        for k, count in enumerate(occ):
            cx = 0.5 - span / 2 + (k + 0.5) * step
            ax.hlines(energy, cx - bar_w / 2, cx + bar_w / 2, linewidth=2)
            arrows = ["", "↑", "↑↓"][count]
            ax.text(cx, energy, arrows, ha="center", va="bottom", fontsize=12)

    ax.set(ylabel="Orbital energy", xticks=[], title=f"{_mol_label(name)} - Huckel MO diagram", xlim=(0, 1))
    ax.margins(y=0.12)
    _show(fig)

    return energies, orbitals


def ring_strain(name, reference="Cyclohexane"):
    """Estimate relative ring strain (kcal/mol) against a reference cycloalkane."""

    def _energy(compound):
        mol = _embed_3d(compound, optimize=True, add_hs=True)
        if AllChem.MMFFHasAllMoleculeParams(mol):
            props = AllChem.MMFFGetMoleculeProperties(mol)
            ff = AllChem.MMFFGetMoleculeForceField(mol, props)
        else:
            ff = AllChem.UFFGetMoleculeForceField(mol)
        carbons = sum(a.GetSymbol() == "C" for a in mol.GetAtoms())
        return ff.CalcEnergy(), carbons

    E, n = _energy(name)
    Eref, nref = _energy(reference)
    if not n or not nref:
        raise ValueError("Both compounds must contain carbon for this relative estimate.")

    strain = E - n * Eref / nref
    print("Relative strain estimate:", round(strain, 3), "kcal/mol")
    return strain


def hydrogen_replacement(name, carbon_index):
    """Test whether hydrogens on a given carbon are homotopic, enantiotopic, or diastereotopic."""
    mol = _embed_3d(name, optimize=False, add_hs=True)
    if (
        isinstance(carbon_index, bool)
        or not isinstance(carbon_index, Integral)
        or not (0 <= int(carbon_index) < mol.GetNumAtoms())
    ):
        raise ValueError(f"Carbon index {carbon_index!r} is out of range.")

    carbon = mol.GetAtomWithIdx(int(carbon_index))
    if carbon.GetSymbol() != "C":
        raise ValueError(f"Atom {carbon_index} is {carbon.GetSymbol()}, not carbon.")

    hydrogens = [a.GetIdx() for a in carbon.GetNeighbors() if a.GetSymbol() == "H"]
    if not hydrogens:
        raise ValueError(f"Carbon {carbon_index} has no attached hydrogens.")

    products = []
    for h in hydrogens:
        product = Chem.Mol(mol)
        product.GetAtomWithIdx(h).SetIsotope(2)
        Chem.AssignStereochemistryFrom3D(product)
        product = Chem.RemoveHs(product)
        products.append(product)

    if len(products) == 2:
        p1, p2 = products
        mirror = Chem.Mol(p1)
        for atom in mirror.GetAtoms():
            atom.InvertChirality()
        Chem.AssignStereochemistry(mirror, cleanIt=True, force=True)

        if Chem.MolToSmiles(p1, isomericSmiles=True) == Chem.MolToSmiles(p2, isomericSmiles=True):
            print("Homotopic hydrogens")
        elif Chem.MolToSmiles(mirror, isomericSmiles=True) == Chem.MolToSmiles(p2, isomericSmiles=True):
            print("Enantiotopic hydrogens")
        else:
            print("Diastereotopic hydrogens")

    return Draw.MolsToGridImage(
        products,
        legends=[f"D at H{i}" for i in range(1, len(products) + 1)],
        subImgSize=(300, 300),
    )


def competing_reactions(Ea1, Ea2, G1, G2, T=298.15):
    """Compare ideal parallel initial rates and two-product equilibrium at T (K).

    Supply Arrhenius activation energies Ea and standard reaction Gibbs
    energies G in kJ/mol. Equal prefactors and common rate-law terms are
    assumed for the rates; equilibrium requires interconversion and ideal
    activities. Neither limit estimates isolated yield.
    """
    from scipy.special import expit

    for val, label in [(Ea1, "Ea1"), (Ea2, "Ea2"), (G1, "G1"), (G2, "G2")]:
        if not np.isfinite(val):
            raise ValueError(f"{label} must be finite.")
    if not np.isfinite(T) or T <= 0:
        raise ValueError("T must be a positive temperature in kelvin.")

    R = 0.008314  # kJ/mol/K
    kinetic = expit((Ea2 - Ea1) / (R * T))
    thermo = expit((G2 - G1) / (R * T))

    # Ea is not a transition-state Gibbs energy. Never join it to ΔG°
    # on a shared free-energy coordinate.
    fig, axes = _subplots(1, 2, figsize=(9, 4))
    for ax, values, label in zip(axes, [(Ea1, Ea2), (G1, G2)],
                                 ["Arrhenius Ea", "Reaction ΔG°"]):
        ax.bar(["Path 1", "Path 2"], values, color=["tab:blue", "tab:orange"])
        ax.axhline(0, color="black", linewidth=0.6)
        ax.set(ylabel=f"{label} (kJ/mol)")
    fig.tight_layout()
    _show(fig)

    print("Initial rate shares (equal prefactors and common rate law):")
    print(f"Product 1: {kinetic * 100:.2f}%")
    print(f"Product 2: {(1 - kinetic) * 100:.2f}%")

    print("\nEquilibrium product distribution (ideal, interconverting products):")
    print(f"Product 1: {thermo * 100:.2f}%")
    print(f"Product 2: {(1 - thermo) * 100:.2f}%")
    return {"temperature_k": T, "initial_rate_fractions": (kinetic, 1 - kinetic),
            "equilibrium_fractions": (thermo, 1 - thermo)}


def _acid_percentages(constants, ph):
    # Adjacent species have ratio 10**(pH - pKa_i). Scale by the most
    # abundant form before exponentiating, then normalize all forms together.
    ratios = np.asarray(ph)[..., None] - constants
    logs = np.cumsum(ratios, axis=-1)
    logs = np.concatenate((np.zeros_like(logs[..., :1]), logs), axis=-1)
    weights = 10.0 ** (logs - logs.max(axis=-1, keepdims=True))
    return 100 * weights / weights.sum(axis=-1, keepdims=True)


def acid_base(pKa, pH=None):
    """Plot ideal protonation percentages; return them by form at a supplied pH.

    Enter one pKa, successive macroscopic pKas in increasing order, or
    "H2SO4" (illustrative aqueous values -3 and 1.99). Forms are ordered
    from fully protonated to fully deprotonated. This model neglects
    activity corrections and is not accurate for concentrated acids.
    """
    sulfuric = isinstance(pKa, str) and pKa.strip().lower() in {
        "h2so4", "h₂so₄", "sulfuric acid", "sulphuric acid"}
    constants = np.atleast_1d([-3., 1.99] if sulfuric else pKa)
    if (constants.ndim != 1 or not constants.size or constants.dtype.kind not in "iuf"
            or not np.isfinite(constants).all() or np.any(constants[1:] < constants[:-1])):
        raise ValueError("Enter a finite pKa, an increasing list of pKa values, or H2SO4.")
    constants = constants.astype(float)
    if pH is not None and (np.ndim(pH) or np.asarray(pH).dtype.kind not in "iuf" or not np.isfinite(pH)):
        raise ValueError("pH must be a finite number.")

    if sulfuric:
        labels = ["H2SO4", "HSO4-", "SO4^2-"]
        print("H2SO4: approximate aqueous pKas −3 and 1.99. Ideal model; concentrated solutions can differ.")
    elif len(constants) == 1:
        labels = ["Protonated", "Deprotonated"]
    else:
        labels = ["Fully protonated"] + [f"Lost {i} H+" for i in range(1, len(constants))] + ["Fully deprotonated"]
    x = np.linspace(min(0, constants[0] - 2), max(14, constants[-1] + 2), 500)
    fig, ax = _subplots()
    for label, curve in zip(labels, _acid_percentages(constants, x).T):
        ax.plot(x, curve, label=label)
    for i, value in enumerate(constants, 1):
        ax.axvline(value, color="gray", linestyle="--", label=f"pKa{i} = {value:g}")
    ax.set(xlabel="pH", ylabel="Population (%)")
    ax.legend()
    ax.grid()
    _show(fig)

    if pH is not None:
        percentages = dict(zip(labels, map(float, _acid_percentages(constants, float(pH)))))
        for label, percent in percentages.items():
            print(f"{label}: {percent:.2f}%")
        return percentages


def solvent_energy(name, basis="6-31g"):
    """Compare RHF/ddCOSMO solvation energies across common organic solvents."""
    scf = _require_module("pyscf.scf", "%pip install pyscf")
    solvent = _require_module("pyscf.solvent", "%pip install pyscf")

    mol, qm = quantum_molecule(name, basis)
    solvents = {
        "Vacuum": 1.0,
        "Hexane": 1.89,
        "Benzene": 2.27,
        "Chloroform": 4.81,
        "Acetone": 20.7,
        "Ethanol": 24.55,
        "Water": 78.4,
    }

    energies = {}
    for medium, dielectric in solvents.items():
        mf = scf.RHF(qm)
        if medium != "Vacuum":
            mf = solvent.ddCOSMO(mf)
            mf.with_solvent.eps = dielectric
        E = mf.kernel()
        if mf.converged:
            energies[medium] = E

    if "Vacuum" not in energies:
        raise ValueError("Vacuum calculation failed.")

    vacuum = energies["Vacuum"]
    relative = {s: (E - vacuum) * 627.509 for s, E in energies.items()}

    fig, ax = _subplots()
    ax.bar(relative.keys(), relative.values())
    ax.tick_params(axis="x", labelrotation=45)
    ax.set(ylabel="Relative electronic energy (kcal/mol)", title=_mol_label(name))
    _show(fig)

    return relative


def orbital_diagram(name, n=5, basis="6-31g"):
    """Plot RHF frontier molecular orbital energy levels around the HOMO-LUMO gap."""
    scf = _require_module("pyscf.scf", "%pip install pyscf")

    mol, qm = quantum_molecule(name, basis)
    mf = scf.RHF(qm).run()
    if not mf.converged:
        raise ValueError("SCF failed to converge.")

    E = mf.mo_energy * 27.2114
    homo = int(np.where(mf.mo_occ > 0)[0][-1])
    start = max(0, homo - n + 1)
    end = min(len(E), homo + n + 1)

    fig, ax = _subplots(figsize=(6, 8))
    for i in range(start, end):
        ax.hlines(E[i], 0.3, 0.7)
        if i <= homo:
            ax.text(0.5, E[i], "↑↓", ha="center", va="bottom")
            label = "HOMO" if i == homo else f"HOMO-{homo - i}"
        else:
            label = "LUMO" if i == homo + 1 else f"LUMO+{i - homo - 1}"
        ax.text(0.73, E[i], label)

    ax.set(ylabel="Orbital energy (eV)", xticks=[], xlim=(0, 1.1), title=_mol_label(name))
    _show(fig)


def similarity_matrix(names):
    """Compute and plot a pairwise Morgan-fingerprint Tanimoto similarity matrix."""
    from rdkit import DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    names = list(names)
    if not names:
        raise ValueError("Supply at least one compound.")

    labels = [_mol_label(name) for name in names]
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fingerprints = [generator.GetFingerprint(molecule(name)) for name in names]

    n = len(names)
    matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            matrix[i, j] = DataStructs.TanimotoSimilarity(fingerprints[i], fingerprints[j])

    fig, ax = _subplots(figsize=(7, 6))
    image = ax.imshow(matrix, vmin=0, vmax=1)
    fig.colorbar(image, ax=ax, label="Tanimoto similarity")
    ax.set_xticks(range(n), labels, rotation=45, ha="right")
    ax.set_yticks(range(n), labels)

    for i in range(n):
        for j in range(n):
            color = "white" if matrix[i, j] < 0.5 else "black"
            ax.text(j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", color=color)

    fig.tight_layout()
    _show(fig)
    return matrix


def atom_economy(reactants, product, coefficient=1):
    """Calculate percent atom economy from [(reactant, stoichiometry), ...] and product."""
    def checked(n):
        if isinstance(n, bool) or not isinstance(n, Real) or not isfinite(n) or n <= 0:
            raise ValueError("All stoichiometric coefficients must be positive and finite.")
        return n

    coefficient = checked(coefficient)
    total_mass = sum(checked(n) * Descriptors.MolWt(molecule(name)) for name, n in reactants)
    if not isfinite(total_mass) or total_mass <= 0:
        raise ValueError("Total reactant mass must be positive.")

    product_mass = Descriptors.MolWt(molecule(product)) * coefficient
    economy = 100 * product_mass / total_mass
    print("Atom economy:", round(economy, 2), "%")
    return economy
