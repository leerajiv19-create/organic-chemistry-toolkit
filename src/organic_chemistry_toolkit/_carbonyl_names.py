"""Small whole-name grammar for carbonyl partners, independent of the donor.

Return O-first SMILES so ordered magnesium replay can track the same atoms.
Parsing a name does not establish compatibility with any reaction.
"""

import re

from rdkit import Chem
from ._exam_names import _ROOTS as _STEMS, _from_name, _phenyl

_CHAINS = {stem: "C" * n for n, stem in enumerate(_STEMS, 1)}
_RINGS = {"cyclo" + stem: "C1" + chain[1:] + "1" for stem, chain in _CHAINS.items()
          if 4 <= len(chain) <= 8}
_ALKYL = {stem + "yl": graph for stem, graph in {**_CHAINS, **_RINGS}.items()}
_ALDEHYDES = {stem + "anal": "O=" + chain for stem, chain in _CHAINS.items() if len(chain) >= 2}
_ALDEHYDES.update({"acetaldehyde": "O=CC", "propionaldehyde": "O=CCC", "benzaldehyde": "O=Cc1ccccc1"})


def _substituted(name):
    """Reuse the drawing grammar, including its locant and CIP checks."""
    name = re.sub(r"^\([0-9rs,]+\)-", lambda m: m[0].upper(), name)
    try:
        graph = Chem.MolFromSmiles(_from_name(name)[0])
    except ValueError:
        return
    oxygens = [a for a in graph.GetAtoms() if a.GetAtomicNum() != 6]
    if len(oxygens) == 1 and oxygens[0].GetAtomicNum() == 8:
        return Chem.MolToSmiles(graph, rootedAtAtom=oxygens[0].GetIdx())


def _aldehyde(name: str) -> str | None:
    """An alkanal, ring carbaldehyde, or terminal cycloalkyl-substituted alkanal."""
    if name in _ALDEHYDES:
        return _ALDEHYDES[name]
    if name.endswith("benzaldehyde") and (aryl := _phenyl(name.removesuffix("benzaldehyde"))):
        return "O=C" + aryl
    if name.endswith("anecarbaldehyde") and (ring := _RINGS.get(name.removesuffix("anecarbaldehyde"))):
        return "O=C" + ring
    match = re.fullmatch(r"([1-9]\d?)-(cyclo[a-z]+)yl([a-z]+)anal", name)
    if match and match[2] in _RINGS and (chain := _CHAINS.get(match[3])):
        if len(chain) == int(match[1]) >= 2:
            return "O=" + chain + _RINGS[match[2]]
    if name.endswith("anal"):
        return _substituted(name)
    return None


def _carbonyl(name: str) -> str | None:
    """Require an unambiguous ketone position; never guess a missing locant."""
    if name in {"h2c=o", "methanal", "formaldehyde"}:
        return "O=C"
    if name in {"acetone", "propanone", "butanone"}:
        return "O=C(C)C" + ("C" if name == "butanone" else "")
    if name.endswith("anone") and (ring := _RINGS.get(name.removesuffix("anone"))):
        return "O=" + ring
    parts = name.split()
    if len(parts) == 3 and parts[2] == "ketone" and all(p in _ALKYL for p in parts[:2]):
        return f"O=C({_ALKYL[parts[0]]}){_ALKYL[parts[1]]}"
    return _substituted(name) if name.endswith("one") else _aldehyde(name)
