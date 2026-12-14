from rdkit import Chem
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from .core import _embed_3d, _require_module, _safe_gasteiger


def quantum_molecule(name, basis="sto-3g"):
    """Build an embedded RDKit molecule and closed-shell PySCF Mole object."""
    gto = _require_module("pyscf.gto", "%pip install pyscf")
    mol = _embed_3d(name, optimize=True, add_hs=True)

    positions = mol.GetConformer().GetPositions()
    atoms = [(atom.GetSymbol(), tuple(positions[atom.GetIdx()])) for atom in mol.GetAtoms()]

    charge = Chem.GetFormalCharge(mol)
    electrons = sum(atom.GetAtomicNum() for atom in mol.GetAtoms()) - charge
    if electrons % 2:
        raise ValueError("This closed-shell workflow does not support odd-electron molecules.")

    qm = gto.M(
        atom=atoms,
        basis=basis,
        unit="Angstrom",
        charge=charge,
        spin=0,
        verbose=0,
    )
    return mol, qm


def molecular_orbitals(name, basis="sto-3g"):
    """Run RHF and visualize the HOMO and LUMO orbitals in 3D."""
    py3Dmol = _require_module("py3Dmol", "%pip install py3Dmol")
    scf = _require_module("pyscf.scf", "%pip install pyscf")
    cubegen = _require_module("pyscf.tools.cubegen", "%pip install pyscf")

    mol, qm = quantum_molecule(name, basis)
    mf = scf.RHF(qm).run()
    if not mf.converged:
        raise ValueError("SCF calculation did not converge.")

    occ = np.where(mf.mo_occ > 0)[0]
    unocc = np.where(mf.mo_occ == 0)[0]
    if not len(occ) or not len(unocc):
        raise ValueError("Both occupied (HOMO) and virtual (LUMO) orbitals are required.")

    homo = int(occ[-1])
    lumo = int(unocc[0])
    energies = mf.mo_energy * 27.2114

    print(f"HOMO: {energies[homo]:.3f} eV")
    print(f"LUMO: {energies[lumo]:.3f} eV")
    print(f"HOMO-LUMO gap: {energies[lumo] - energies[homo]:.3f} eV")

    viewer = py3Dmol.view(width=800, height=400, viewergrid=(1, 2))
    mol_block = Chem.MolToMolBlock(mol)

    for i, orbital in enumerate([homo, lumo]):
        with TemporaryDirectory() as tmp:
            filename = str(Path(tmp) / "orbital.cube")
            cubegen.orbital(qm, filename, mf.mo_coeff[:, orbital], nx=60, ny=60, nz=60)
            cube = Path(filename).read_text()

        viewer.addModel(mol_block, "mol", viewer=(0, i))
        viewer.setStyle({"stick": {}}, viewer=(0, i))
        viewer.addVolumetricData(
            cube, "cube", {"isoval": 0.03, "color": "blue", "opacity": 0.7}, viewer=(0, i)
        )
        viewer.addVolumetricData(
            cube, "cube", {"isoval": -0.03, "color": "red", "opacity": 0.7}, viewer=(0, i)
        )
        viewer.zoomTo(viewer=(0, i))

    viewer.show()


def electrostatic_surface(name):
    """Render a 3D van der Waals surface colored by Gasteiger partial charges."""
    py3Dmol = _require_module("py3Dmol", "%pip install py3Dmol")
    mol = _embed_3d(name, optimize=True, add_hs=True)
    charges = _safe_gasteiger(mol)

    lines = Chem.MolToPDBBlock(mol).splitlines()
    ptable = Chem.GetPeriodicTable()
    atom_iter = zip(mol.GetAtoms(), charges)
    pqr = []

    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            atom, charge = next(atom_iter)
            radius = ptable.GetRvdw(atom.GetAtomicNum())
            pqr.append(line[:54] + f" {charge:8.4f} {radius:7.4f}")

    viewer = py3Dmol.view(width=600, height=450)
    viewer.addModel("\n".join(pqr), "pqr")
    viewer.setStyle({"stick": {}})
    viewer.addSurface(
        py3Dmol.VDW,
        {
            "opacity": 0.85,
            "volscheme": {"gradient": "rwb", "min": -0.3, "max": 0.3},
        },
    )
    viewer.zoomTo()
    viewer.show()
