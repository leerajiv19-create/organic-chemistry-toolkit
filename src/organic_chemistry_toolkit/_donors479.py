"""Explicit succinimide and haloacetate partners; pyrrolic N-desulfonylation."""

_BROMO = "pyrrole or imidazole ring bromination with NBS"
_CHLORO = "pyrrole or imidazole ring chlorination with NCS"
_IODO = "pyrrole or imidazole ring iodination with NIS"
_ETHER = tuple(f"primary alcohol carboxymethylation with {x}acetic acid" for x in ("chloro", "bromo"))
_RELEASE = "N-benzenesulfonyl pyrrole or indole deprotection"
_STEPS = (_BROMO, _CHLORO, _IODO, *_ETHER, _RELEASE)


def _families():
    # Either edge of the five-membered ring can be fused. The imidazole
    # C2 between the nitrogens is not an ordinary electrophilic C4/C5 site.
    site = ";R1;+0;$(c1cccn1),$(c1ccnc1),$(c1cncn1):1]"
    for name, x in ((_BROMO, "Br"), (_CHLORO, "Cl"), (_IODO, "I")):
        yield (
            name, "[cH" + site + ".[N;D3;$(N1C(=O)[CH2][CH2]C1=O):2]-[" + x + ":3]"
            ">>[cH0:1]-[" + x + ":3].[NH:2]",
            "[cH0" + site + "-[" + x + ":3]>>[cH:1].[" + x + ":3]N1C(=O)CCC1=O",
            "Limiting N-halosuccinimide under electrophilic conditions, without radical "
            "initiation. Compare pyrrolic or imidazole ring C-H sites. Check N-halogenation, "
            "other activated rings and further substitution. No site ratio assigned.",
            ("Cn1cccc1", "O=C1CCC(=O)N1" + x), ("Cn1cccc1" + x, "O=C1CCC(=O)N1"),
        )
    for name, x in zip(_ETHER, ("Cl", "Br")):
        alcohol = "[CH2;$(C-[#6]):1]-"
        acid = "[CH2:4]-[C:5](=[O:6])-[OH:7]"
        yield (
            name, alcohol + "[OH:2].[" + x + ":3]-" + acid + ">>[CH2:1]-[OH0:2]-" + acid + ".[" + x + "H:3]",
            alcohol + "[O;D2:2]-" + acid + ">>[CH2:1]-[OH:2]." + x + acid,
            "Use the haloacetate under basic conditions with enough base to neutralize the "
            "acid and generate alkoxide. SN2 at CH2, then acidify. HX denotes the formal "
            "acid equivalent. Hydrolysis of the haloacetate competes.",
            ("CCCO", x + "CC(=O)O"), ("CCCOCC(=O)O", x),
        )
    pyrrole = ";$(n1cccc1):1]"
    yield (
        _RELEASE,
        "[nH0;D3" + pyrrole + "-[S:2](=[O:3])(=[O:4])-[c:5]1[cH:6][cH:7][cH:8][cH:9][cH:10]1"
        ">>[nH:1].[S:2](=[O:3])(=[O:4])(-O)-[c:5]1[cH:6][cH:7][cH:8][cH:9][cH:10]1",
        "[nH" + pyrrole + ">>[nH0:1]S(=O)(=O)c1ccccc1",
        "Hydrolytic N-desulfonylation with aqueous base, then workup. Benzenesulfonic "
        "acid is the neutral representation of the sulfonate. Check other base-sensitive sites.",
        ("O=S(=O)(c1ccccc1)n1cccc1",), ("c1cc[nH]c1", "O=S(=O)(O)c1ccccc1"),
    )


def _restrictions():
    common = {"charged site": "[!+0]", "reactive acyl site": "C(=O)[Cl,Br,I]",
              "epoxide": "[O;r3]", "peroxide": "OO"}
    ring = {**common, "other donor": "[N;!$(NC=O)]", "thiol or sulfide": "[SX2,SH]",
            "alkene or alkyne": "C=,#C", "phenol": "c[OH]", "aldehyde": "[CH]=O",
            "other electron-rich ring": "[o,s]"}
    ether = {**common, "other nucleophile": "[N,n,S]", "additional alcohol": "[OH].[OH]",
             "other carbonyl on alcohol": "[OH][CX4].C=O", "other leaving group": "[OH][CX4].[CX4][Cl,Br,I]"}
    return {_BROMO: ring, _CHLORO: ring, _IODO: ring, **{name: ether for name in _ETHER},
            _RELEASE: {**common, "hydrolyzable site": "[$(C=O),$(C#N),$([CX4][Cl,Br,I])]",
                       "additional sulfur": "S.S"}}
