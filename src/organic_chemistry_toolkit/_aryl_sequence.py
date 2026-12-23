"""Nitrate a haloarene before methoxide substitution; keep inactive intermediates."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_KEY = "HNO3/H+ then NaOMe"
_NAME = "nitration then methoxide challenge"
_ESTER = Chem.MolFromSmarts("c-C(=O)O[CH3]")
_SUB = rdChemReactions.ReactionFromSmarts("[c:1]-[F,Cl,Br]>>[c:1]-OC")


def _register(add):
    add(_KEY, _NAME, "Nitrate the ring, then test methoxide displacement on each isolated intermediate.",
        "One aryl halide, optionally with methyl esters. Separate the acid before adding methoxide.",
        "COC(=O)c1ccc(F)cc1", _NAME)


def _site(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() != 1
            or not m.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))
            or any(a.GetFormalCharge() or a.GetAtomMapNum() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())):
        return None
    halides = m.GetSubstructMatches(Chem.MolFromSmarts("c-[F,Cl,Br]"))
    esters = m.GetSubstructMatches(_ESTER)
    if len(halides) == 1 and len(esters) <= 2 and m.GetNumAtoms() == 7 + 4 * len(esters):
        return halides[0]
    return None


def _activated(m, ipso, nitro):
    return any(len(Chem.GetShortestPath(m, ipso, i)) in (2, 4)
               for i in [nitro, *(s[0] for s in m.GetSubstructMatches(_ESTER))])


def _ledger(m, x, active):
    if active:
        return "O=[N+]([O-])O.[Na+].C[O-]", ("O", f"[Na+].[{m.GetAtomWithIdx(x).GetSymbol()}-]")
    return "O=[N+]([O-])O", ("O",)


def _predict(m, medium, temperature, notes):
    from .planning import _reaction_outcomes

    site = _site(m)
    if not site or medium not in {"", "methanol", "meoh"}:
        notes.append("Require a single halobenzene with at most two methyl ester groups.")
        return []
    ipso, x = site
    first = _reaction_outcomes(m, "aromatic nitration", explain=True)
    if first["hit_match_cap"] or first["invalid_outcomes"]:
        return []
    notes.append("Assume mononitration under sufficiently strong conditions, isolation and acid "
                 "removal before methoxide. Substitution requires ortho/para activation; "
                 "otherwise show the recovered nitro intermediate. Net endpoints only.")
    rows = []
    for entry in first["ranked_outcomes"]:
        nitro = entry["why"]["changes"]["template_sites"][1][1]
        product, = entry["products"]
        active = _activated(m, ipso, nitro)
        if active:
            (graph,), = _SUB.RunReactants((Chem.MolFromSmiles(product),))
            Chem.SanitizeMol(graph)
            product = Chem.MolToSmiles(graph)
        inputs, extras = _ledger(m, x, active)
        changes = {"aryl_sequence": active, "net_inputs": inputs, "coproducts": extras}
        detail = (f"Install nitro at C[{nitro}]. " + (f"Methoxide replaces the halide at C[{ipso}]."
                  if active else "No ortho or para electron sink supports addition–elimination."))
        row = _row(product, _NAME, _NAME, detail, "No stereocenter formed.", changes)
        preferred = (entry["products"] in first["major_outcomes"] and active and temperature is None
                     and len(Chem.GetShortestPath(m, ipso, nitro)) in (2, 4))
        row.update(sites={1: (0, nitro), 2: (0, ipso), 3: (0, x)}, within=int(preferred))
        rows.append(row)
    return rows


def _endpoint(m, row):
    invalid = None, _NAME, "Incorrect nitration or displacement site."
    site = _site(m)
    if not site or row.template != _NAME:
        return invalid
    ipso, x = site
    nitro = row.sites.get(1, (0, -1))[1]
    if (row.sites != {1: (0, nitro), 2: (0, ipso), 3: (0, x)}
            or (nitro,) not in m.GetSubstructMatches(Chem.MolFromSmarts("[cH]"))):
        return invalid
    active = _activated(m, ipso, nitro)
    if (row.changes.get("aryl_sequence") != active
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _ledger(m, x, active)):
        return invalid
    graph = Chem.RWMol(Chem.CombineMols(m, Chem.MolFromSmiles("[N+](=O)[O-]")))
    graph.AddBond(nitro, m.GetNumAtoms(), Chem.BondType.SINGLE)
    graph.GetAtomWithIdx(m.GetNumAtoms()).SetNumRadicalElectrons(0)
    if active:
        graph.ReplaceAtom(x, Chem.Atom(8))
        graph.AddBond(x, graph.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    return graph, _NAME, "Verified aromatic substitution positions and halide fate."
