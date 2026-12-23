"""Successive imine/enamine, optional ketal and amide hydrolysis after isolation."""

from rdkit import Chem

from ._carbonyl_flow import _Replay, _open_acetal
from ._exam_workups import _row

_IMINE = Chem.MolFromSmarts("[CX3;!$(C-[!#6])]=!@[NX2;D2]-[CX4,c]")
_ENAMINE = Chem.MolFromSmarts("[CH,CH2]=!@[CX3;!$(C-[O,S])]-!@[NH]-[CX4]")
_KETAL = Chem.MolFromSmarts("[CX4;$(C(-[#6])(-[#6]))]1[OX2][CH2][CH2][OX2]1")
_AMIDE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])-!@[NX3;H1]-[CX4,c]")
_NAME = "imine and amide hydrolysis"
_MIXED = "successive acid hydrolysis"


def _site(m):
    imines = m.GetSubstructMatches(_IMINE)
    enamines = m.GetSubstructMatches(_ENAMINE)
    ketals = m.GetSubstructMatches(_KETAL)
    amides = m.GetSubstructMatches(_AMIDE)
    if (len(imines) + len(enamines) != 1 or len(ketals) > 1
            or len(amides) != 1 or len(Chem.GetMolFrags(m)) != 1
            or m.GetStereoGroups() or any(a.GetFormalCharge() or a.GetAtomMapNum()
                                         or a.GetNumRadicalElectrons() or a.GetIsotope()
                                         for a in m.GetAtoms())):
        return None
    if enamines:
        alpha, c, n, _ = enamines[0]
    else:
        c, n, _ = imines[0]
        alpha = None
    _, acyl, o, leaving, _ = amides[0]
    if n == leaving:
        return None
    oxygens = {i for i, _ in m.GetSubstructMatches(Chem.MolFromSmarts("[O]=[#6]"))}
    ketal = ()
    if ketals:
        center, first, _, _, second = ketals[0]
        ketal = (center, first, second)
        oxygens.update((first, second))
    if any(a.GetAtomicNum() != 6 and a.GetIdx() not in {n, leaving, *oxygens} for a in m.GetAtoms()):
        return None
    if any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
           and not {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & {n, *oxygens}
           and {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} != {alpha, c} for b in m.GetBonds()):
        return None
    return c, n, acyl, o, leaving, alpha, ketal


def _inventory(site):
    c, n, acyl, _, leaving, alpha, ketal = site
    bonds = [(c, n), (acyl, leaving)]
    if ketal:
        bonds.extend((ketal[0], oxygen) for oxygen in ketal[1:])
    indices = (*site[:5], *((alpha,) if alpha is not None else ()), *ketal)
    return ("[OH3+].O.O" + (".O" if ketal else ""), bonds,
            {i: (0, j) for i, j in enumerate(indices, 1)})


def _flow(m, site):
    c, n, acyl, o, leaving, alpha, ketal = site
    acid = m.GetNumAtoms()
    first, second = acid + 1, acid + 2
    feed = Chem.MolFromSmiles(_inventory(site)[0])
    path = _Replay(Chem.CombineMols(m, feed), list(range(acid, acid + feed.GetNumAtoms())))
    if ketal:
        _open_acetal(path, *ketal, acid + 3, acid)
    for carbon, acceptor, water, nitrogen in ((c, n, first, n), (acyl, o, second, leaving)):
        imine = carbon == c
        if imine and alpha is not None:
            h = path.hydrogen(acid)
            path.step("Protonate the enamine carbon to form the iminium ion",
                      ((alpha, c), (alpha, h), .35), ((acid, h), acid, -.35), (n, (n, c), .35))
        else:
            path.proton("Activate the imine" if imine else "Activate the amide under forcing conditions",
                        acid, acceptor)
        path.step("Add water to the electrophilic carbon", (water, (water, carbon), .35),
                  ((carbon, acceptor), acceptor, -.35))
        path.proton("Deprotonate the incoming water", water, acid)
        path.proton("Protonate nitrogen before cleavage", acid, nitrogen)
        oxygen = water if imine else o
        path.step("Form the carbonyl and release the amine", (oxygen, (oxygen, carbon), .35),
                  ((carbon, nitrogen), nitrogen, -.35))
        path.proton("Regenerate the acid catalyst", oxygen, acid)
    return path


def _complete(m, temperature, notes):
    site = _site(m)
    if not site or temperature is not None and temperature < 60:
        return None
    p = _flow(m, site)
    fragments = Chem.CanonSmiles(Chem.MolToSmiles(Chem.RemoveHs(p.state))).split(".")
    fragments.remove("[OH3+]")
    c, n, acyl, _, leaving, alpha, ketal = site
    inputs, bonds, sites = _inventory(site)
    changes = {"dual_hydrolysis": site, "net_inputs": inputs, "coproducts": ("[OH3+]",),
               "broken_bonds": bonds}
    name = _MIXED if alpha is not None or ketal else _NAME
    group = "enamine" if alpha is not None else "imine"
    if ketal:
        notes.append(f"Open the cyclic ketal at C[{ketal[0]}], releasing ethylene glycol. "
                     "The sequence is illustrative, not a rate comparison.")
    row = _row(fragments[0], name, name,
               f"Hydrolyze the {group} at C[{c}]–N[{n}]. Prolonged heating also cleaves C[{acyl}]–N[{leaving}].",
               f"The {group} geometry is lost; remote configurations are retained.", changes)
    row["products"] = tuple(fragments)
    row["sites"] = sites
    notes.append(f"{group.capitalize()} cleavage is easier. Complete amide hydrolysis assumes prolonged heating "
                 "in aqueous acid. Show neutral fragments after separate isolation; the catalytic "
                 "replay omits reversible protonation of released amines in acid.")
    return row


def _endpoint(m, row):
    site = _site(m)
    invalid = None, _NAME, "Inconsistent hydrolysis sites or inventory."
    if not site or row.changes.get("dual_hydrolysis") != site:
        return invalid
    c, n, acyl, _, leaving, alpha, ketal = site
    inputs, bonds, sites = _inventory(site)
    name = _MIXED if alpha is not None or ketal else _NAME
    if (row.template != name or row.sites != sites or row.changes.get("broken_bonds") != bonds
            or row.changes.get("net_inputs") != inputs or row.changes.get("coproducts") != ("[OH3+]",)):
        return invalid
    graph = Chem.RWMol(m)
    if alpha is not None:
        graph.GetBondBetweenAtoms(alpha, c).SetBondType(Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(alpha, c).SetStereo(Chem.BondStereo.STEREONONE)
        graph.ReplaceAtom(alpha, Chem.Atom(6))
    if ketal:
        for oxygen in ketal[1:]:
            graph.RemoveBond(ketal[0], oxygen)
        graph.AddBond(ketal[0], graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    for carbon, nitrogen, order in ((c, n, Chem.BondType.DOUBLE), (acyl, leaving, Chem.BondType.SINGLE)):
        graph.RemoveBond(carbon, nitrogen)
        graph.ReplaceAtom(nitrogen, Chem.Atom(7))
        graph.AddBond(carbon, graph.AddAtom(Chem.Atom(8)), order)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, name, f"Verified both C–N cleavages and addition of {2 + bool(ketal)} waters."


def _path(m, row):
    target, kind, note = _endpoint(m, row)
    if target is None:
        raise ValueError(note)
    if (row.mechanism != kind or Chem.CanonSmiles(".".join(row.products))
            != Chem.CanonSmiles(Chem.MolToSmiles(target))):
        raise ValueError("Hydrolysis products must include each detached fragment with the correct charge.")
    return _flow(m, row.changes["dual_hydrolysis"]).steps
