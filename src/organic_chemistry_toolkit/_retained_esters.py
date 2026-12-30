"""Reconstruct ester goals from alkoxy or phenolic acyl arms of inventory feeds."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions
from ._fluoride495 import _REDUCE


_N_ACYL = Chem.MolFromSmarts("NC=O")
_ESTER = Chem.MolFromSmarts("[#6]-[CX3;+0](=[OX1])-!@[OX2;+0]-[CX4;+0]")
_ARYL_ESTER = Chem.MolFromSmarts("[#6]-[CX3;+0](=[OX1])-!@[OX2;+0]-[c;+0]")
_RECAP = rdChemReactions.ReactionFromSmarts(
    "[c:1]-[OH;D1;+0:2].[#0]-[CX3:3](=[O:4])-[#6:5]>>[c:1]-[OH0:2]-[C:3](=[O:4])-[#6:5]")
_ALKYL_RECAP = rdChemReactions.ReactionFromSmarts(
    "[CX4:1]-[OH;D1;+0:2].[#0]-[CX3:3](=[O:4])-[#6:5]>>[C:1]-[OH0:2]-[C:3](=[O:4])-[#6:5]")
_ENDINGS = {
    "LiAlH4 ester reduction": "[CH2;D2;+0:1]-[OH;D1;+0:2]",
    "DIBAL-H ester reduction": "[CH;D2;+0:1](=[O:2])",
    "ester hydrolysis": "[CX3;+0:1](=[O:2])-[OH;D1;+0]",
}
_REBUILD = {
    name: rdChemReactions.ReactionFromSmarts(
        "[#6:5]-" + site + ".[OH;D1;+0:3]-[CX4;+0:4]>>[#6:5]-[CH0:1](=[OH0:2])-[OH0:3]-[C:4]")
    for name, site in _ENDINGS.items()
}


def _ester_handles(feeds):
    """Remember detached alcohols as lookup keys only, including isotopes and stereo."""
    handles = set()
    for feed in feeds:
        if feed.count("O") < 2 or "=" not in feed:
            continue
        mol = Chem.MolFromSmiles(feed)
        for _, c, _, o, _ in mol.GetSubstructMatches(_ESTER):
            graph = Chem.RWMol(mol)
            graph.RemoveBond(c, o)
            atom = graph.GetAtomWithIdx(o)
            atom.SetNumExplicitHs(1)
            atom.SetNoImplicit(True)
            ids = next(group for group in Chem.GetMolFrags(graph) if o in group)
            if c in ids:
                continue
            # A detached polyol could reattach through the wrong oxygen.
            if any(i != o and graph.GetAtomWithIdx(i).GetAtomicNum() == 8
                   and graph.GetAtomWithIdx(i).GetTotalNumHs() for i in ids):
                continue
            handles.add(Chem.MolFragmentToSmiles(graph, atomsToUse=list(ids)))
    return tuple(Chem.MolFromSmiles(s) for s in sorted(handles))


def _phenolic_acyl_handles(feeds, *, alkyl=False):
    """Keep the acyl side only. The oxygen stays with the target hydroxyl."""
    arms = set()
    for feed in feeds:
        if (not alkyl and "c" not in feed) or feed.count("O") < 2 or "=" not in feed:
            continue
        mol = Chem.MolFromSmiles(feed)
        for _, c, _, o, _ in mol.GetSubstructMatches(_ESTER if alkyl else _ARYL_ESTER):
            bond = mol.GetBondBetweenAtoms(c, o)
            cut = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
            ids = next(group for group in Chem.GetMolFrags(cut) if c in group)
            arms.add(Chem.MolFragmentToSmiles(cut, atomsToUse=list(ids)))
    return tuple(Chem.MolFromSmiles(s) for s in sorted(arms))


def _precursors(goal, handles, excluded, acyl=(), alkyl=(), prepared=()):
    """Restore the lost arm; the entire ester must still be synthesized and replayed."""
    seen = set()
    rules = [(name, rule, handles) for name, rule in _REBUILD.items() if handles]
    if handles and goal.HasSubstructMatch(_N_ACYL):
        rules.append((_REDUCE, _REBUILD["LiAlH4 ester reduction"], handles))
    if acyl:
        rules.append(("ester hydrolysis", _RECAP, acyl))
    if alkyl and prepared:
        rules.append(("ester hydrolysis", _ALKYL_RECAP, alkyl))
    for name, rule, partners in rules:
        if name in excluded or not goal.HasSubstructMatch(rule.GetReactantTemplate(0)):
            continue
        for partner in partners:
            for ester, in rule.RunReactants((goal, partner)):
                if Chem.SanitizeMol(ester, catchErrors=True):
                    continue
                key = name, Chem.MolToSmiles(ester)
                # Rebuilding every possible alkyl ester adds many dead ends.
                # Admit this cut only at an exact stock-side meeting.
                if rule is _ALKYL_RECAP and key[1] not in prepared:
                    continue
                if key not in seen:
                    seen.add(key)
                    yield key
