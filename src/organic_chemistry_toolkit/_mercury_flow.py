"""Formal aqueous Hg(II) hydration of straight-chain monoalkynes.

Use HgOAc+ / acetate for bookkeeping, not a speciation assignment. Combine
pi activation and water capture without assigning a free vinyl cation, bridge
geometry or enol E/Z. Assume protonolysis and an aqueous acid shuttle; omit
ligand exchange and solvent relays. Internal orientations are not ranked.
"""

from rdkit import Chem

from ._carbonyl_flow import _Replay


def _mercury_path(m, row):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings()
            or any(a.GetAtomicNum() != 6 or a.GetDegree() > 2 or a.GetFormalCharge()
                   or a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   for a in m.GetAtoms())
            or [b.GetBondType() for b in m.GetBonds() if b.GetBondType() != Chem.BondType.SINGLE]
            != [Chem.BondType.TRIPLE]):
        raise ValueError("Requires one neutral, unlabeled straight-chain monoalkyne.")

    terminal = row.template == "terminal alkyne hydration"
    pattern = "[CH]#[C]-C" if terminal else "C-[C]#[C]-C"
    matches = m.GetSubstructMatches(Chem.MolFromSmarts(pattern), uniquify=False)
    if (row.mechanism != "alkyne hydration"
            or not (terminal or row.template == "internal alkyne hydration")
            or not any(row.sites == {i: (0, j) for i, j in enumerate(match, 1)}
                       for match in matches)):
        raise ValueError("Hydration template or sites do not match this alkyne.")
    target, = row.products
    c = row.sites[2][1]  # carbon receiving oxygen
    alpha = row.sites[1 if terminal else 3][1]
    water = m.GetNumAtoms()
    acid, acetate = water + 1, water + 2
    reagents = Chem.MolFromSmiles("O.[OH3+].[O-]C(C)=O")
    hg = water + reagents.GetNumAtoms()
    catalyst = Chem.MolFromSmiles("[Hg+]OC(C)=O")
    reagents = Chem.CombineMols(reagents, catalyst)
    path = _Replay(Chem.CombineMols(m, reagents), [water, acid])
    path.step("Formal Hg(II) addition and water attack on the activated alkyne",
              ((c, alpha), (alpha, hg), 0.35), (water, (water, c), -0.35))
    path.proton("Acetate removes a proton to give a vinylmercury enol", water, acetate)
    h = path.hydrogen(acetate)
    path.step("Formal protonolysis replaces HgOAc with H, releasing the enol",
              ((alpha, hg), (alpha, h), 0.35), ((acetate, h), acetate, -0.35))
    h = path.hydrogen(acid)
    path.step("Enol tautomerization: protonate carbon as oxygen forms the C=O bond",
              ((c, alpha), (alpha, h), 0.35), ((acid, h), acid, -0.35),
              (water, (water, c), 0.35))
    path.proton("Water deprotonates the ketone oxygen and regenerates hydronium", water, acid)
    if not path.matches(target, ["[OH3+]", "CC(=O)[O-]", Chem.MolToSmiles(catalyst)]):
        raise ValueError("Hydration did not reproduce the selected ketone and catalyst fragments.")
    return path.steps
