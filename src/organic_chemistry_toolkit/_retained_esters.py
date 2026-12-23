"""Reconstruct an ester goal with the actual alkoxy group of an inventory feed."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions


_ESTER = Chem.MolFromSmarts("[#6]-[CX3;+0](=[OX1])-!@[OX2;+0]-[CX4;+0]")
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


def _precursors(goal, handles, excluded):
    """Restore the lost arm; the entire ester must still be synthesized and replayed."""
    if not handles:
        return
    seen = set()
    for name, rule in _REBUILD.items():
        if name in excluded or not goal.HasSubstructMatch(rule.GetReactantTemplate(0)):
            continue
        for alcohol in handles:
            for ester, in rule.RunReactants((goal, alcohol)):
                if Chem.SanitizeMol(ester, catchErrors=True):
                    continue
                key = name, Chem.MolToSmiles(ester)
                if key not in seen:
                    seen.add(key)
                    yield key
