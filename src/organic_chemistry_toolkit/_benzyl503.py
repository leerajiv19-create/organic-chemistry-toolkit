"""Pair-specific compatibility exceptions for existing primary SN2 templates.

Call _conditional only after the usual input checks fail. Keep the original
templates, inverse cuts and competition groups (including drawn NH identity).
"""
from functools import lru_cache

from rdkit import Chem

from . import _primary_transfer as _primary, _pyridone_transfer as _pyr


_AZOLE = frozenset(name for tail in _pyr._HALIDES for name in _primary._RING_SITES[tail])
_STEPS = _AZOLE | _pyr._BY_SITE.keys()
_BENZYL = "[Cl,Br,I;D1]-[CH2;D2;+0]-c1ccccc1"
_BOC = "[NH;D2;+0](-[#6;!$(C=O)])-C(=O)OC([CH3])([CH3])[CH3]"
_AMIDE = "[NH;D2;+0](-[#6;!$(C=O)])-C(=O)-[#6]"
_AZA = "[nH0;D2;+0;r6]"
_NOTE = (
    "Assume limiting primary benzyl halide and mild dry carbonate in polar aprotic "
    "solvent at ambient temperature. Check competing carbamate or amide alkylation "
    "and aza-N quaternization where present; spectator survival is conditional. "
    "Avoid strong base and acidic workup with Boc. No site preference is implied."
)


@lru_cache(maxsize=None)
def _query(smarts):
    return Chem.MolFromSmarts(smarts)


def _conditional(reaction, mols):
    """Permit one specified spectator, never a general relaxation for alkyl halides."""
    if reaction not in _STEPS or len(mols) != 2:
        return False
    halide, ring = mols
    if not halide.HasSubstructMatch(_query(_BENZYL)):
        return False
    azole = reaction in _AZOLE
    # Require all pyridine-like nitrogens to belong to the reacting azole.
    if azole:
        nitrogens = {i for i, in ring.GetSubstructMatches(_query("[nH0;D2]"))}
        sites = ring.GetSubstructMatches(_query("[nH;r5]1:[c,n]:[c,n]:[c,n]:[c,n]:1"))
        if not nitrogens or not any(nitrogens.issubset(site) for site in sites):
            return False
        if halide.HasSubstructMatch(_query("[nH0;D2]")):
            return False

    from .lookup import _input_restrictions

    exceptions = 0
    for slot, mol in enumerate(mols):
        if len(Chem.GetMolFrags(mol)) != 1:
            return False
        if any(mol.HasSubstructMatch(_query(pattern)) for pattern in (
                "[OH,NH2,SH]", "[#6]-[SX2]-[#6]", "[CX4]-OS(=O)(=O)[#6]",
                "[CX3;H1,$(C(-[#6])-[#6])]=O")):
            return False
        for label, pattern in _input_restrictions(reaction, slot).items():
            matches = mol.GetSubstructMatches(_query(pattern), maxMatches=2)
            if not matches:
                continue
            if len(matches) != 1 or exceptions:
                return False
            if label == "other protic group":
                allowed = (_BOC,) if azole else (_BOC, _AMIDE)
            elif label == "other aromatic nitrogen" and not azole:
                allowed = (_AZA,)
            else:
                return False
            if not any(match[0] == matches[0][0] for smarts in allowed
                       for match in mol.GetSubstructMatches(_query(smarts))):
                return False
            exceptions += 1
    return exceptions == 1
