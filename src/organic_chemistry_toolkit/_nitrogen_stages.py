"""Ordered nitrogen transformations: net endpoints, not full arrow paths."""

from types import SimpleNamespace

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from . import _onium_elimination as _onium
from ._exam_workups import _row

_HOFMANN = "excess MeI then Ag2O/H2O then heat"
_CURTIUS = "NaN3 then H2O/heat"
_KEYS = {_HOFMANN, _CURTIUS}
_NAMES = {_HOFMANN: "methylation and Hofmann elimination",
          _CURTIUS: "acyl chloride to amine via Curtius rearrangement"}
# Per ammonium ion, half of Ag2O + H2O supplies one Ag+ and one OH-.
_INVENTORY = {
    _HOFMANN: ("CI.[Ag+].[OH-]", ("[Ag+].[I-]", "O")),
    _CURTIUS: ("[Na+].[N-]=[N+]=[N-].O", ("[Na+].[Cl-]", "N#N", "O=C=O")),
}
_ACYL = Chem.MolFromSmarts("[CX4,c]-[CX3](=[OX1])-[Cl;D1]")
_AMINE = rdChemReactions.ReactionFromSmarts("[#6:1]-[CX3](=[OX1])-Cl>>[*:1]-[NH2]")


def _register(add):
    add(_HOFMANN + "|excess CH3I then Ag2O/H2O then heat", _NAMES[_HOFMANN],
        "Methylation gives an ammonium iodide. Silver oxide in water exchanges iodide "
        "for hydroxide; heating gives an alkene and a tertiary amine.",
        "One neutral tertiary alkylamine and one elimination cycle with an accessible anti beta H.",
        "CC(N(C)C)CC", _NAMES[_HOFMANN])
    add(_CURTIUS + "|NaN3 then H2O, heat", _NAMES[_CURTIUS],
        "Azide displaces chloride. Heating the acyl azide gives an isocyanate and N2. "
        "Water capture and decarboxylation give the primary amine.",
        "One simple acyl chloride. Add water only after azide substitution; no alcohol trap.",
        "CC[C@H](C)C(=O)Cl", _NAMES[_CURTIUS])


def _prepare(m, key):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                   or a.GetAtomMapNum() for a in m.GetAtoms())):
        return None
    hetero = sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6)
    if key == _CURTIUS and hetero == [8, 17]:
        return m.GetSubstructMatch(_ACYL)
    if key == _HOFMANN and hetero in ([7], [7, 8]):
        if 8 in hetero:
            ketone = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]"))
            if not ketone:
                return None
        site = m.GetSubstructMatch(Chem.MolFromSmarts("[NX3;D3;H0]"))
        if site and 8 in hetero and len(Chem.GetShortestPath(m, site[0], ketone[1])) < 5:
            return None
        if site:
            ion = Chem.RWMol(m)
            ion.GetAtomWithIdx(site[0]).SetFormalCharge(1)
            ion.AddBond(site[0], ion.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(ion)
            return ion
    return None


def _predict(m, key, medium, temperature, notes):
    if key == _CURTIUS and medium in {"etohthenwater", "meohthenwater"}:
        notes.append("Conditional amine endpoint: assume the alcohol used in the azide stage is "
                     "removed before heating in water. Alcoholysis of the acyl chloride or "
                     "isocyanate capture as a carbamate can compete. No overall preference.")
        medium = "water"
    if medium not in {"", "water", "h2o", "aqueous"} or temperature is not None and temperature <= 25:
        notes.append("Require a heated aqueous final stage." + (
            " Alcohol can trap the isocyanate as a carbamate." if key == _CURTIUS else ""))
        return []
    source = _prepare(m, key)
    if not source:
        notes.append("Require one neutral tertiary alkylamine." if key == _HOFMANN else
                     "Require one acyl chloride without competing functional groups.")
        return []
    inputs, extras = _INVENTORY[key]
    name = _NAMES[key]
    changes = {"nitrogen_stages": key, "net_inputs": inputs, "coproducts": extras}
    if key == _HOFMANN:
        notes.append("One methylation cycle. Count one Ag+ and OH- equivalent from wet "
                     "Ag2O per iodide; AgI precipitates. Only the final E2 uses the anti model.")
        rows = _onium._predict(source, medium, temperature, notes)
        for row in rows:
            edits = row["changes"]
            n, _, _ = edits.pop("onium_elimination")
            methyl = m.GetNumAtoms()
            edits["broken_bonds"].insert(0, (methyl, methyl + 1))
            edits.update(changes, formed_bonds=[(n, methyl)])
            row.update(mechanism=name, template=name)
        return rows

    (amine,), = _AMINE.RunReactants((m,))
    Chem.SanitizeMol(amine)
    group, carbon, _, chloride = source
    changes.update(broken_bonds=[(carbon, chloride), (group, carbon)],
                   formed_bonds=[(group, m.GetNumAtoms() + 1)])
    row = _row(Chem.MolToSmiles(amine), name, name,
               f"The group at C[{group}] migrates to nitrogen; C[{carbon}] leaves as CO2.",
               "Migration retains spatial arrangement; CIP priorities can change.", changes)
    row["sites"] = {i: (0, j) for i, j in enumerate(source, 1)}
    notes.append("Assume acyl azide formation before aqueous heating and excess water "
                 "for isocyanate hydrolysis. Show the neutral amine; track NaCl, N2 and CO2 separately.")
    return [row]


def _endpoint(m, row, key):
    """Check the staged ledger and independently reconstruct the organic endpoint."""
    invalid = None, "", "Inconsistent nitrogen stages, site or product inventory."
    source = _prepare(m, key)
    edits = row.changes
    if (not source or edits.get("nitrogen_stages") != key or row.template != _NAMES[key]
            or (edits.get("net_inputs"), edits.get("coproducts")) != _INVENTORY[key]):
        return invalid
    if key == _HOFMANN:
        if (set(row.sites) != {1, 2, 3}
                or any(not isinstance(v, tuple) or len(v) != 2 for v in row.sites.values())):
            return invalid
        site = tuple(row.sites[i][1] for i in (1, 2, 3))
        methyl = m.GetNumAtoms()
        if (edits.get("formed_bonds") != [(site[0], methyl)]
                or edits.get("broken_bonds", [])[:1] != [(methyl, methyl + 1)]):
            return invalid
        final = SimpleNamespace(template=_onium._NAME, sites=row.sites, products=row.products,
                                changes=dict(edits, onium_elimination=site, net_inputs=_onium._BASE,
                                             broken_bonds=edits["broken_bonds"][1:], coproducts=("O",)))
        graph, _, note = _onium._endpoint(source, final)
        return graph, _NAMES[key], note

    group, carbon, oxygen, chloride = source
    if (row.sites != {i: (0, j) for i, j in enumerate(source, 1)}
            or edits.get("broken_bonds") != [(carbon, chloride), (group, carbon)]
            or edits.get("formed_bonds") != [(group, m.GetNumAtoms() + 1)]):
        return invalid
    # Replace the ligand in its original neighbor slot for spatial retention.
    graph = Chem.RWMol(m)
    graph.ReplaceAtom(carbon, Chem.Atom(7))
    for i in sorted((oxygen, chloride), reverse=True):
        graph.RemoveAtom(i)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAMES[key], "Checked migration with retention, one-carbon loss, NaCl, N2 and CO2."
