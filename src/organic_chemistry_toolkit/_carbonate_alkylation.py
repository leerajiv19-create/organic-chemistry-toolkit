"""Competing O-ethylations of monohydroxybenzoic acids under staged conditions."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "2 Na2CO3 then EtBr then H3O+"
_INPUTS = "[O-]C(=O)[O-].[O-]C(=O)[O-].CCBr.[OH3+]"
_EXTRAS = ("O=C([O-])O", "O=C([O-])O", "[Br-]", "O")


def _register(add):
    add(_KEY + "|2 Na2CO3 then CH3CH2Br then H3O+", "competitive O-ethylation",
        "Deprotonate the acid first, then the phenol. Compare the two oxygen nucleophiles.",
        "One hydroxybenzoic acid, two carbonate equivalents, one bromoethane, then acid workup. "
        "Assumes phenoxide formation; solvent and ion pairing can alter competition.",
        "O=C(O)c1ccc(O)cc1", "Williamson ether synthesis")


def _flow(m, acid, phenol, attack):
    n = m.GetNumAtoms()
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_INPUTS)), [acid, phenol, n + 11])
    p.proton("Carbonate removes the more acidic carboxyl proton first", acid, n)
    p.proton("A second carbonate can deprotonate the phenol", phenol, n + 4)
    group = "Phenoxide" if attack == phenol else "Carboxylate"
    p.step(f"{group} attacks the primary ethyl carbon as bromide leaves (SN2)",
           (attack, (attack, n + 9), .35), ((n + 9, n + 10), n + 10, -.35))
    p.proton("Acid workup protonates the remaining organic anion", n + 11,
             acid if attack == phenol else phenol)
    return p


def _predict(m, medium, temperature, notes):
    acid = m.GetSubstructMatch(Chem.MolFromSmarts("c-C(=O)[OH]"))
    phenol = m.GetSubstructMatch(Chem.MolFromSmarts("c-[OH]"))
    if (not acid or not phenol or m.GetNumAtoms() != 10 or len(Chem.GetMolFrags(m)) != 1
            or not m.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or medium not in {"", "acetone", "dmf", "acetonitrile", "mecn"}):
        notes.append("Use one neutral monohydroxybenzoic acid. The acid quench comes last.")
        return []
    rank = temperature is None and not medium and not m.GetBondBetweenAtoms(acid[0], phenol[0])
    notes.append("Two carbonate ions are shown as separate bases. Sodium ions, further bicarbonate "
                 "neutralization and gas evolution during workup are omitted.")
    if rank:
        notes.append("Course assumption: with both groups deprotonated, the more basic phenoxide "
                     "is the preferred nucleophile. Ester formation can compete; no ratio inferred.")
    else:
        notes.append("Ortho proximity or specified conditions: no relative rate assigned.")
    rows = []
    for attack in (phenol[1], acid[3]):
        ether = attack == phenol[1]
        sites = (acid[3], phenol[1], attack)
        path = _flow(m, *sites)
        fragments = Chem.GetMolFrags(path.state, asMols=True)
        product, = [part for part in fragments if part.GetRingInfo().NumRings()]
        row = _row(Chem.MolToSmiles(Chem.RemoveHs(product)), "SN2",
                   "phenoxide O-ethylation" if ether else "carboxylate O-ethylation",
                   "Phenoxide attack gives an ether." if ether else
                   "The resonance-stabilized carboxylate can also give an ester.",
                   "The electrophilic carbon is CH2.",
                   {"carbonate_ethylation": sites, "net_inputs": _INPUTS, "coproducts": _EXTRAS})
        row["sites"] = {i: (0, atom) for i, atom in enumerate(sites, 1)}
        row["priority"] = int(rank and ether)
        rows.append(row)
    return rows


def _path(m, row):
    path = _flow(m, *row.changes["carbonate_ethylation"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Ethylation did not recover the selected product and workup fragments.")
    return path.steps
