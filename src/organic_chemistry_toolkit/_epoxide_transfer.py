"""Carbonyl homologation with an explicit methylide and terminal azole opening."""

from ._azole_substitution import _ORIENTATIONS, _ring
from ._primary_transfer import _HYDROXYETHYL, _restrictions as _primary_restrictions

_YLIDES = ("Corey-Chaykovsky epoxidation with dimethylsulfonium methylide",
           "Corey-Chaykovsky epoxidation with dimethylsulfoxonium methylide")
_OPEN = tuple(f"terminal epoxide opening by pyrrole or azole ({site})"
              for site, *_ in _ORIENTATIONS)
_STEPS = _YLIDES + _OPEN


def _families():
    # Map 1 is the only possible new stereocenter. The carbonyl O becomes
    # the epoxide O; the methylene carbon comes from the anionic terminus.
    for degree, (name, oxide) in enumerate(zip(_YLIDES, ("", "(=O)")), 3):
        sulfur = "S" + oxide + "(C)C"
        ylide = "[CH2-][S+]" + oxide + "(C)C"
        yield (
            name,
            "[CX3;+0;$(C(-[#6])-[#6]),$([CH]-[#6]):1]=[O;D1;+0:2]."
            f"[CH2-;D1:3]-[S+;D{degree};$(S" + oxide + "([CH3])([CH3])[CH2-]):4]"
            ">>[C:1]1-[O:2]-[CH2;+0:3]-1.[S;+0:4]",
            "[CX4;R1,R2;$(C(-[#6])(-[#6])1OC1),$([CH](-[#6])1OC1):1]1-"
            "[O;D2;+0:2]-[CH2;D2;+0:3]-1>>[C:1]=[O:2].[CH2-:3][S+]" + oxide + "(C)C",
            "Use the specified preformed sulfur ylide in dry aprotic medium. "
            "Methylene addition gives a betaine; alkoxide displacement of the "
            "sulfur group closes the epoxide. No face preference. Check enolization "
            "and competing reaction at other electrophiles before workup.",
            ("CC(=O)c1ccccc1", ylide), ("CC1(c2ccccc2)CO1", sulfur),
        )

    for offset, (_, donor, residue) in enumerate(_ORIENTATIONS):
        # The C–O bond to map 1 is never broken. Keep the same neighbor
        # order for map 1 (O, CH2, unmapped substituents) on both sides.
        center = "[CX4;+0;$([CH](-[#6])-[#6]),$(C(-[#6])(-[#6])-[#6]):1]"
        epoxide = "[O;D2;+0:8]1-" + center + "-[CH2;D2;+0:2]-1"
        opened = "[OH;D1;+0:8]-" + center + "-[CH2;D2;+0:2]-!@"
        yield (
            _OPEN[offset],
            epoxide + "." + _ring(offset, attached=False, query=True, fused=True)
            + ">>[OH:8]-[C:1]-[CH2:2]-" + _ring(offset, attached=True, query=False),
            opened + _ring(offset, attached=True, query=True, fused=True)
            + ">>[OH0:8]1-[C:1]-[CH2:2]-1." + _ring(offset, attached=False, query=False),
            "Preform the azolide or pyrrolide, then add a terminal epoxide. "
            "Backside attack at CH2 breaks its C-O bond. Protonate the remaining "
            "alkoxide in a separate workup. Compare N orientations and C capture. "
            "Check internal attack, especially at a benzylic center; no acid activation assumed.",
            ("CC1CO1", donor), ("CC(O)C" + residue,),
        )


def _restrictions():
    blocked = {
        "protic site": "[OH,NH,NH2,nH,SH]",
        "other charge": "[!+0;!$([CH2-][S+]);!$([S+][CH2-])]",
        "multiple carbonyl groups": "C=O.C=O",
        "conjugated acceptor": "C=C-C=O",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "other electrophile": "[$([O;r3]),$(C#N),$(S(=O)Cl)]",
        "ylide on substrate": "[CH2-].C=O",
    }
    rules = {name: blocked.copy() for name in _YLIDES}
    base = _primary_restrictions()
    for name, parent in zip(_OPEN, _HYDROXYETHYL):
        rules[name] = base[parent].copy()
    return rules
