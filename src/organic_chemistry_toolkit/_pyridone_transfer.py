"""Competing N/O capture by the conjugate base of a drawn pyridone."""

from . import _primary_transfer as _primary

_STEPS = tuple(f"2-pyridone {site}-alkylation with primary {label}"
               for label, *_ in _primary._GROUPS for site in ("N", "O"))
# Sulfonates compare the two ring sites only. Halides also compare an
# exocyclic amino group through the planner's shared alkylation handler.
_OTHER_SITE = {name: _STEPS[i ^ 1] for i, name in enumerate(_STEPS) if i >= 6}
_FOUR = tuple(f"4-pyridone {site}-alkylation with primary {label}"
              for label, *_ in _primary._GROUPS[:3] for site in ("N", "O"))
_HALIDES = {tail: (*_STEPS[2*i:2*i+2], *_FOUR[2*i:2*i+2])
            for i, (_, tail, _) in enumerate(_primary._GROUPS[:3])}
_BY_SITE = {name: pair for names in _HALIDES.values() for pair in (names[:2], names[2:]) for name in pair}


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
                "can affect selectivity. Protonated leaving group denotes acid trapped by base. "
                "Check any free aryl amino group for competing alkylation.",
                ("CC" + tail, "O=c1cccc[nH]1"), (example, tail),
            )


def _four_families():
    # Include both sides of the ring: do not pair a carbonyl with a remote NH.
    def ring(n):
        return ("[c;R1;+0:4]1:[c;R1;+0:6]:[c;R1;+0:7]:" + n +
                ":[c;R1;+0:8]:[c;R1;+0:9]:1")

    lactam = "[O;D1;+0:3]=" + ring("[nH;R1;D2;+0:5]")
    restore = "[O:3]=[c:4]1:[c:6]:[c:7]:[nH:5]:[c:8]:[c:9]:1"
    for tail, (_, _, nitrogen, oxygen) in _HALIDES.items():
        partner = _primary._CARBON + f"-[{tail};D1;+0:2]"
        for name, product, cut, example in (
            (nitrogen, "[O:3]=[c:4]1:[c:6]:[c:7]:[nH0:5](-[C:1]):[c:8]:[c:9]:1",
             "[O;D1;+0:3]=" + ring("[nH0;R1;D3;+0:5](-!@" + _primary._CARBON + ")"), "CCn1ccc(=O)cc1"),
            (oxygen, "[C:1]-[O:3]-[c:4]1:[c:6]:[c:7]:[nH0:5]:[c:8]:[c:9]:1",
             _primary._CARBON + "-!@[O;D2;+0:3]-" + ring("[n;R1;D2;+0:5]"), "CCOc1ccncc1"),
        ):
            yield (
                name, partner + "." + lactam + ">>" + product + ".[*H:2]",
                cut + ">>[C:1]" + tail + "." + restore,
                "Deprotonate 4-pyridone with base in dry polar aprotic solvent. Compare N and O "
                "capture of one equivalent of methyl or primary halide. Check competing aryl amino "
                "alkylation. No site preference; HX denotes the acid trapped by base.",
                ("CC" + tail, "O=c1cc[nH]cc1"), (example, tail),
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
    rules = {name: blocked.copy() for name in (*_STEPS, *_FOUR)}
    for name in _BY_SITE:
        # Compare a single exocyclic amine on the nucleophile. An N-substituted
        # lactam cannot donate a second N-H, but may still undergo O-alkylation.
        rules[name].update({
            "other protic group": "[O,N;!H0;!$([NH2]-c)]",
            "competing amine": "[NX3;+0;!$(NC=O);!$(NS(=O)=O);!$([NH2]-c)]",
            "multiple amino sites": "[NH2].[NH2]",
            "amino electrophile": "[NH2].[CX4][Cl,Br,I]",
            "other aromatic nitrogen": "[nH0;!$([n;D3]:c=O);!$(n:c:[n;D3]:c=O)]",
            "additional ring carbonyl": "[O]=[c;!$(c:[nH0;D3])].[O]=[c;!$(c:[nH0;D3])]",
            "cyclic imide": "O=c:[nH]:c=O",
        })
    return rules
