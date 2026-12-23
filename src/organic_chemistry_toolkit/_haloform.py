"""Exhaustive methyl ketone iodination, cleavage and optional acid workup."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_BASE = "I2/NaOH"
_ACID = "I2/NaOH then H3O+"
_KEYS = {_BASE, _ACID}
_SITE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])-[CH3]")


def _register(add):
    for name, endpoint in ((_BASE, "carboxylate"), (_ACID, "acid after separate workup")):
        add(name, "haloform cleavage",
            f"Three enolate iodinations enable hydroxide addition and C–C cleavage. Gives the {endpoint}.",
            "Excess iodine in aqueous base. One simple methyl ketone; other functional groups excluded.",
            "CC(=O)c1ccccc1", "haloform cleavage")


def _inputs(key):
    return "II.II.II.[OH-].[OH-].[OH-].[OH-]" + (".[OH3+]" if key == _ACID else "")


def _flow(m, key, sites):
    c, o, methyl = sites
    n = m.GetNumAtoms()
    hydroxide = n + 9
    expose = [methyl, hydroxide]
    if key == _ACID:
        expose.append(n + 10)
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_inputs(key))), expose)
    for i in range(3):
        base, iodine = n + 6 + i, n + 2 * i
        h = p.hydrogen(methyl)
        p.step(f"Remove methyl-side H {i+1} and form the enolate",
               (base, (base, h), .35), ((methyl, h), (methyl, c), -.35), ((c, o), o, .35))
        p.step(f"Restore the carbonyl and install iodine {i+1} at the alpha carbon",
               (o, (o, c), .35), ((c, methyl), (methyl, iodine), -.35),
               ((iodine, iodine + 1), iodine + 1, .35))
    p.step("Hydroxide adds to the triiodomethyl ketone",
           (hydroxide, (hydroxide, c), .35), ((c, o), o, -.35))
    p.step("Restore C=O and release the triiodomethyl anion",
           (o, (o, c), .35), ((c, methyl), methyl, -.35))
    p.proton("Form iodoform and leave the carboxylate in base", hydroxide, methyl)
    if key == _ACID:
        p.proton("Separate acid workup protonates the carboxylate", n + 10, hydroxide)
    return p


def _predict(m, key, medium, notes):
    match = m.GetSubstructMatch(_SITE)
    if (not match or len(Chem.GetMolFrags(m)) != 1
            or medium not in {"", "water", "h2o", "aqueous"}
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() or (a.GetAtomicNum() != 6 and a.GetIdx() != match[2])
                   for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   and b.GetIdx() != m.GetBondBetweenAtoms(match[1], match[2]).GetIdx()
                   for b in m.GetBonds())):
        notes.append("Use one simple methyl ketone and aqueous conditions.")
        return []
    sites = match[1:]
    carbon = m.GetAtomWithIdx(match[0])
    if carbon.GetTotalNumHs() and carbon.GetDegree() > 1:
        notes.append("Other alpha iodination can compete; the haloform pathway assumes methyl-side iodination.")
        if carbon.GetChiralTag():
            notes.append("An enolizable neighboring stereocenter may epimerize; exact stereo withheld.")
            return []
    p = _flow(m, key, sites)
    mapping = []
    parts = Chem.GetMolFrags(p.state, asMols=True, fragsMolAtomMapping=mapping)
    groups = [Chem.MolToSmiles(Chem.RemoveHs(part)) for part in parts]
    product = groups.pop(next(i for i, ids in enumerate(mapping) if sites[0] in ids))
    notes.append("Three I₂ and four OH⁻ equivalents in the net ledger. Na⁺ omitted. "
                 "Iodoform forms alongside the acyl fragment. I₂ represents electrophilic iodine.")
    reason = ("Acidification follows cleavage; the acid is the isolation product."
              if key == _ACID else "The basic endpoint is a carboxylate, not a neutral acid.")
    row = _row(product, "haloform cleavage", "haloform cleavage", reason,
               "No new stereocenter assigned.",
               {"haloform": sites, "net_inputs": _inputs(key), "coproducts": tuple(groups)})
    row["sites"] = {i: (0, atom) for i, atom in enumerate(sites, 1)}
    return [row]


def _path(m, key, row):
    p = _flow(m, key, row.changes["haloform"])
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Haloform replay differs from the reported endpoint or coproducts.")
    return p.steps
