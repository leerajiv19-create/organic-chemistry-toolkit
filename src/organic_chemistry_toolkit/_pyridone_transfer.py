"""Competing N/O capture by the conjugate base of drawn 2-pyridone."""

from . import _primary_transfer as _primary

_STEPS = tuple(f"2-pyridone {site}-alkylation with primary {label}"
               for label, *_ in _primary._GROUPS for site in ("N", "O"))
_OTHER_SITE = {name: _STEPS[i ^ 1] for i, name in enumerate(_STEPS)}


def _families():
    # Map the same O, C2 and N through both resonance descriptions. The
    # remaining four carbons must belong to this ring, not a second azine.
    center = "[c;R1;+0;$(c1:n:c:c:c:c:1):4]"
    edge = center + ":"
    lactam = "[O;D1;+0:3]=" + edge + "[nH;D2;R1;+0:5]"
    restore = "[O:3]=[c:4]:[nH:5]"
    names = iter(_STEPS)
    for label, tail, leaving in _primary._GROUPS:
        degree = 2 if tail.startswith("O") else 1
        partner = _primary._CARBON + f"-[{leaving};D{degree};H0;+0:2]"
        for product, cut, example in (
            ("[nH0:5]:[c:4]=[O:3]", "[nH0;D3;R1;+0:5]:" + center + "=[O;D1;+0:3]",
             "CCn1ccccc1=O"),
            ("[O:3]-[c:4]:[nH0:5]", "[O;D2;+0:3]-" + edge + "[nH0;D2;R1;+0:5]",
             "CCOc1ccccn1"),
        ):
            yield (
                next(names),
                partner + "." + lactam + ">>[C:1]-" + product + ".[*H:2]",
                _primary._CARBON + "-!@" + cut + ">>[C:1]" + tail + "." + restore,
                "Assume base in dry polar aprotic solvent and one equivalent of methyl "
                f"or primary {label}. Deprotonate 2-pyridone at N; the delocalized "
                "anion can attack the alkyl carbon through either N or O by SN2. "
                "Compare both alternatives without preference; counterion and solvent "
                "can affect selectivity. Protonated leaving group denotes acid trapped by base.",
                ("CC" + tail, "O=c1cccc[nH]1"), (example, tail),
            )


def _restrictions():
    # Same competing groups as primary azole alkylation, plus other basic
    # aromatic nitrogens and a second lactam carbonyl (e.g. a cyclic imide).
    blocked = {
        **_primary._restrictions(compare_sites=False)[_primary._N[0]],
        "other aromatic nitrogen": "[nH0]",
        "additional ring carbonyl": "O=c.O=c",
        "competing sulfide": "[#6]-[SX2]-[#6]",
    }
    return {name: blocked.copy() for name in _STEPS}
