"""Conditional N-arylation and N-sulfonylation, preserving the drawn NH donor."""
from ._azole_substitution import _ORIENTATIONS, _ring


_ARYL = tuple(f"aryl bromide N-coupling with an azole ({site})"
              for site, *_ in _ORIENTATIONS)
_SULFONYL = tuple(f"indole or azole N-sulfonylation with sulfonyl chloride ({site})"
                  for site, *_ in _ORIENTATIONS)
_OXAZOLIDINONE = "aryl bromide N-coupling with an oxazolidinone"
_LACTAM = "aryl bromide N-coupling with a lactam"
_STEPS = (*_ARYL, _OXAZOLIDINONE, _LACTAM, *_SULFONYL)
_BY_SITE = {name: sites for sites in (_ARYL, _SULFONYL) for name in sites}

_COUPLING = (
    "Screen a ligated Cu(I) catalyst with carbonate in dry polar solvent and heat. "
    "Net C-N coupling; base captures formal HBr. Check catalyst coordination by "
    "basic N sites, aldehyde survival, dehalogenation and competing arylation. "
)


def _families():
    aryl = "[c;D3;+0:1]"
    sulfur = "[S;D4;+0;$(S(=O)(=O)-[#6]):1]"
    for names, center, atom, halide, feed, fragment, conditions in (
        (_ARYL, aryl, "c", "Br", "Brc1ccccc1", "c1ccccc1-",
         _COUPLING),
        (_SULFONYL, sulfur, "S", "Cl", "CS(=O)(=O)Cl", "CS(=O)(=O)",
         "Use limiting sulfonyl chloride and carbonate in dry polar aprotic solvent. "
         "N attack at sulfur displaces chloride; base captures formal HCl. Check "
         "hydrolysis, sulfonyl transfer and compatibility with aldehydes and basic N. "),
    ):
        for offset, name in enumerate(names):
            donor, residue = (
                ("Cc1cc[nH]n1", "n2ccc(C)n2"),
                ("Cc1cc[nH]n1", "n2nccc2C"),
                ("Cc1cnc[nH]1", "n2cnc(C)c2"),
            )[offset]
            nh = _ring(offset, attached=False, query=True, fused=True)
            linked = _ring(offset, attached=True, query=True, fused=True)
            if offset == 0:
                # Other orientations already require two ring nitrogens.
                scope = "$(n1:n:a:a:a:1),$(n1:a:n:a:a:1)"
                if names == _SULFONYL:
                    scope += ",$(n1ccc2ccccc12)"
                    # One or two pyridine-like nitrogens on the fused
                    # six-membered ring do not provide a second N-H.
                    from itertools import combinations
                    for count in (1, 2):
                        for sites in combinations(range(4), count):
                            edge = "".join("[nH0;D2]" if i in sites else "c" for i in range(4))
                            scope += f",$(n1ccc2{edge}c12)"
                    donor, residue = "c1ccc2[nH]ccc2c1", "n1ccc2ccccc12"
                nh = nh.replace(":3]", f";{scope}:3]")
                linked = linked.replace(":3]", f";{scope}:3]")
            yield (
                name,
                center + f"-[{halide};D1;+0:2]." + nh + f">>[{atom}:1]-"
                + _ring(offset, attached=True, query=False) + f".[{halide}H:2]",
                center + "-!@" + linked + f">>[{atom}:1]{halide}."
                + _ring(offset, attached=False, query=False),
                conditions + "Compare all N orientations and possible C attack; no "
                "preference assigned. Reverse restores the indicated NH tautomer.",
                (feed, donor), (fragment + residue, halide),
            )

    for name, site, ring in (
        (_OXAZOLIDINONE, "$(N1C(=O)O[CX4][CX4]1)", "N1C(=O)OCC1"),
        (_LACTAM, "r4,r5,r6,r7,r8;$(N(@[CX4])@[C](=O)@[#6])", "N1C(=O)CCC1"),
    ):
        yield (
            name,
            aryl + f"-[Br;D1;+0:2].[NH;D2;+0;{site}:3]>>[c:1]-[NH0:3].[BrH:2]",
            aryl + f"-!@[NH0;D3;+0;{site}:3]>>[c:1]Br.[NH:3]",
            _COUPLING + ("Use limiting lactam for mono-coupling. Check further "
                         "arylation and tertiary alcohol compatibility. " if name == _LACTAM else "")
            + "Compare O coupling, ring opening and epimerization at enolizable sites. "
            "No selectivity assigned.",
            ("Brc1ccccc1", ring), ("c1ccccc1" + ring, "Br"),
        )


def _restrictions():
    common = {
        "other protic group": "[O,S,N;!H0]",
        "additional aromatic NH": "[nH].[nH]",
        "charged site other than nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "alkyl halide": "[CX4]-[Cl,Br,I]",
        "epoxide": "[O;r3]",
        "acyl halide": "[C](=O)[F,Cl,Br,I]",
        "Michael acceptor": "C=C-C=O",
    }
    coupling = {
        **common,
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
        "competing halide": "[I,Br;!$(Br-c)]",
        "multiple aryl bromides": "c-Br.c-Br",
        "tethered bromide": "[nH,NH].c-Br",
        "terminal alkyne": "[CH]#C",
    }
    rules = {name: coupling.copy() for name in _ARYL}
    for name in (_OXAZOLIDINONE, _LACTAM):
        rules[name] = {**coupling, "other protic group": "[OH,SH,nH,NH2]",
                       "multiple NH": "[NH].[NH]"}
    # Compare both bromides in a dibromide; still reject a bromide on
    # the lactam itself. Allow only hindered tertiary alcohol spectators.
    del rules[_LACTAM]["multiple aryl bromides"]
    rules[_LACTAM].update({
        "additional bromides": "cBr.cBr.cBr",
        "other protic group": "[SH,nH,NH2,$([OH;!$(O-[CX4;H0]([#6])([#6])[#6])])]",
    })
    for name in _SULFONYL:
        rules[name] = {**common, "multiple sulfonyl halides": "S(=O)(=O)Cl.S(=O)(=O)[F,Cl,Br,I]",
                       "tethered chloride": "[nH].S(=O)(=O)Cl"}
    return rules
