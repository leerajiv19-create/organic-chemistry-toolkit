"""Conditional single SNAr where an additional free nitrogen is present."""

from ._azine_routes import _HALIDES
from ._azole_substitution import _ORIENTATIONS, _ring


_DIAMINES = tuple(f"activated {prefix}azine substitution at a {kind} diamine nitrogen"
                  for _, prefix in _HALIDES for kind in ("primary", "secondary"))
_AMINOAZOLES = tuple(f"activated {prefix}azine substitution with an aminoazole ({kind})"
                     for _, prefix in _HALIDES
                     for kind in ("exocyclic NH2", *(label for label, *_ in _ORIENTATIONS)))
_NH_AZINES = tuple(f"aromatic NH-bearing {prefix}azine substitution with a primary "
                   + ("arylamine" if x == "Cl" else "amine") for x, prefix in _HALIDES)
_STEPS = (*_DIAMINES, *_AMINOAZOLES, *_NH_AZINES)

_FREE = "N;X3;+0;H1,H2;$(N-[CX4,c]);!$(N-[!#6]);!$(N-[CX3,CX2])"
_CONDITIONS = (
    "Single SNAr ortho or para to azine N in polar aprotic solvent with base. "
    "HX denotes acid before base capture. Compare activated sites, further substitution "
    "and cyclization; no preference assigned. "
)


def _amino_ring(offset, attached):
    # Anchor the NH2 to the very ring undergoing N-arylation. Traversing
    # either way covers all four possible carbon positions.
    scope = "$(n1:c(-[NH2]):a:a:a:1),$(n1:a:c(-[NH2]):a:a:1)"
    if not offset:
        scope += ";$(n1:n:a:a:a:1),$(n1:a:n:a:a:1)"
    return _ring(offset, attached=attached, query=True, fused=True).replace(":3]", f";{scope}:3]")


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    site = _activated_ipso(*_AZINE_SITES)
    diamines = iter(_DIAMINES)
    azoles = iter(_AMINOAZOLES)
    for (x, _), nh_name in zip(_HALIDES, _NH_AZINES):
        halo = site + f"-[{x};D1;+0:2]"
        feed = x + "c1ccncc1"
        # A grouped second N requires both free sites on the donor. Explicit
        # H counts also preserve bracketed 15N through both directions.
        for h, product in ((2, "CNCCCNc1ccncc1"), (1, "CN(CCCN)c1ccncc1")):
            spectator = f".[{_FREE}:4])"
            yield (
                next(diamines),
                halo + f".([{_FREE};H{h}:3]" + spectator
                + f">>([c:1]-[NH{h-1}:3].[N:4]).[*H:2]",
                "(" + site + f"-!@[NH{h-1};X3;+0;!$(N-[!#6]);!$(N-[CX3,CX2]):3]"
                + spectator + f">>[c:1]{x}.([NH{h}:3].[N:4])",
                _CONDITIONS + "Limit haloazine with excess diamine. Compare both free "
                "nitrogens and bis-arylation; protection may be needed.",
                (feed, "CNCCCN"), (product, x),
            )

        conditions = (_CONDITIONS + "Compare exocyclic amine attack with ring N attack "
                      "under azolide-forming conditions. Check C attack and annulation. "
                      "Reverse restores the indicated donor tautomer.")
        # The donor ring has one drawn NH and at least one pyridine-like N.
        carbon = ("[c;R1;+0;$(c1:[c,n]:[c,n]:[c,n]:[c,n]:1);"
                  "$(c1:[nH]:a:a:a:1),$(c1:a:[nH]:a:a:1);"
                  "$(c1:[nH0;D2]:a:a:a:1),$(c1:a:[nH0;D2]:a:a:1):4]")
        yield (
            next(azoles),
            halo + ".[NH2;D1;+0:3]-" + carbon + ">>[c:1]-[NH:3]-[c:4].[*H:2]",
            site + "-!@[NH;D2;+0:3]-" + carbon + f">>[c:1]{x}.[NH2:3]-[c:4]",
            conditions, (feed, "Nc1cc[nH]n1"), ("n1ccc(Nc2cc[nH]n2)cc1", x),
        )
        for offset, (donor, residue) in enumerate((
            ("Nc1cc[nH]n1", "n2ccc(N)n2"),
            ("Nc1cc[nH]n1", "n2nccc2N"),
            ("Nc1cnc[nH]1", "n2cnc(N)c2"),
        )):
            yield (
                next(azoles),
                halo + "." + _amino_ring(offset, False) + ">>[c:1]-"
                + _ring(offset, attached=True, query=False) + ".[*H:2]",
                site + "-!@" + _amino_ring(offset, True) + f">>[c:1]{x}."
                + _ring(offset, attached=False, query=False),
                conditions, (feed, donor), (f"n1ccc(-{residue})cc1", x),
            )

        # The ordinary chloroazine/alkylamine rule already accepts [nH].
        carbon = "[c;+0:4]" if x == "Cl" else "[CX4,c;+0:4]"
        yield (
            nh_name,
            "(" + halo + ".[nH;+0:5]).[NH2;D1;+0:3]-" + carbon
            + ">>([c:1]-[NH:3]-[*:4].[nH:5]).[*H:2]",
            "(" + site + "-!@[NH;D2;+0:3]-" + carbon + ".[nH;+0:5])"
            + f">>([c:1]{x}.[nH:5]).[NH2:3]-[*:4]",
            _CONDITIONS + "Use mild acid scavenger and free amine. Check competing "
            "arylation of the substrate NH and the need for protection.",
            (x + "c1ncc2cc[nH]c2n1", "Nc1ccccc1"), ("c1ccc(Nc2ncc3cc[nH]c3n2)cc1", x),
        )


def _restrictions():
    common = {
        "charged species": "[!+0]", "explicit hydrogen": "[#1]",
        "alkyl halide": "[CX4][Cl,Br,I]", "epoxide or aziridine": "[O,N;r3]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "anhydride": "C(=O)OC=O", "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "heterocumulene": "N=C=[O,S]", "conjugate acceptor": "C=C-C=O",
        "OH or SH": "[OH,SH]", "additional aromatic NH": "[nH].[nH]",
        "hydrazine or hydroxylamine": "[NH,NH2]-[N,O]",
    }
    double = f"[{_FREE}].[{_FREE}]"
    diamine = {**common, "third amine": double + f".[{_FREE}]",
               "aromatic NH on diamine": double + ".[nH]"}
    rules = {name: diamine.copy() for name in _DIAMINES}
    # Keep the dedicated chloroazine rules for these donors.
    rules[_DIAMINES[2]]["ethylenediamine"] = "[NH2][CH2][CH2][NH2]"
    rules[_DIAMINES[3]]["piperazine"] = "[NH]1[CX4][CX4][NH][CX4][CX4]1"
    for name in (*_AMINOAZOLES, *_NH_AZINES):
        rules[name] = {**common, "multiple amines": double}
        if name in _NH_AZINES:
            rules[name]["aminoazole donor"] = "[NH2].[nH]"
    return rules
