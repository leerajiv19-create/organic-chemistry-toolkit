"""O- and N-sulfonyl transfer with explicit sulfur donors."""

_TRIFLATE = "phenol triflation with triflic anhydride"
_PYRROLE = "pyrrole N-sulfonylation with sulfonyl chloride"
_ACETYL = "ring acetylation of an N-sulfonyl pyrrole with acetic anhydride"
_STEPS = (_TRIFLATE, _PYRROLE, _ACETYL)
_TF = "S(=O)(=O)C(F)(F)F"
_ANHYDRIDE = "O=S(=O)(C(F)(F)F)O" + _TF


def _families():
    # The bridging oxygen stays with the departing triflate. Both arms
    # can transfer; isotope labels may make the two outcomes distinct.
    arm = "[S;D4;+0;$(S(=O)(=O)C(F)(F)F):2]"
    yield (
        _TRIFLATE,
        "[OH;D1;+0;$(O-c1ccccc1):1]." + arm +
        "-[O;D2;+0:3]-[S;D4;+0;$(S(=O)(=O)C(F)(F)F):4]"
        ">>[OH0:1]-[S:2].[OH:3]-[S:4]",
        "[O;D2;+0;$(O-c1ccccc1):1]-!@" + arm + ">>[OH:1].[S:2]O" + _TF,
        "Dry phenol, triflic anhydride and hindered base at low temperature. "
        "Compare all phenolic sites. Check hydrolysis, further triflation and carbonyl "
        "activation. Assume a tertiary arylsulfonamide survives; check activation "
        "at sulfonyl oxygen. Triflic acid is the formal equivalent trapped by base.",
        ("Oc1ccccc1", _ANHYDRIDE), ("c1ccccc1O" + _TF, "O" + _TF),
    )
    sulfur = "[S;D4;+0;$(S(=O)(=O)-[CX4,c]):1]"
    ring = "$(n1[c;R1][c;R1][c;R1][c;R1]1)"
    yield (
        _PYRROLE,
        sulfur + "-[Cl;D1;+0:2].[nH;D2;R1;+0;" + ring + ":3]"
        ">>[S:1]-[nH0:3].[ClH:2]",
        sulfur + "-!@[nH0;D3;R1;+0;" + ring + ":3]>>[S:1]Cl.[nH:3]",
        "Preform the pyrrolide under dry basic conditions and add limiting sulfonyl "
        "chloride. Check C attack, hydrolysis and base sensitivity. Formal HCl is "
        "captured by base. No N versus C preference assigned.",
        ("CS(=O)(=O)Cl", "c1cc[nH]c1"), ("CS(=O)(=O)n1cccc1", "Cl"),
    )
    # Require an N-sulfonyl substituent on this same nonfused ring.
    n = "[n;R1;$(n-S(=O)(=O)-[CX4,c])]"
    c = "[c;R1]"
    site = f";R1;+0;$(c1{n}{c}{c}{c}1),$(c1{c}{n}{c}{c}1):1]"
    acetyl = "[C;D3;+0:2](=[O;D1;+0:3])(-[CH3;D1:4])"
    yield (
        _ACETYL,
        "[cH" + site + "." + acetyl +
        "-[O;D2:5]-[C;D3:6](=[O;D1:7])-[CH3;D1:8]"
        ">>[cH0:1]-[C:2](=[O:3])-[CH3:4].[OH:5]-[C:6](=[O:7])-[CH3:8]",
        "[cH0" + site + "-!@" + acetyl + ">>[cH:1].[C:2](=[O:3])(-[CH3:4])OC(=O)C",
        "Screen Lewis acid activation of acetic anhydride, then aqueous workup. "
        "Compare free alpha and beta positions without ranking. Check ring deactivation, "
        "desulfonylation, multiple acylation and other aromatic sites.",
        ("CS(=O)(=O)n1cccc1", "CC(=O)OC(C)=O"), ("CC(=O)c1ccn(S(C)(=O)=O)c1", "CC(=O)O"),
    )


def _restrictions():
    shared = {"charge": "[!+0]", "thiol": "[SH]", "peroxide": "OO", "epoxide": "[O;r3]",
              "alkyl halide": "[CX4][Cl,Br,I]", "acyl halide": "C(=O)[F,Cl,Br,I]",
              "isotopic hydrogen": "[#1;!0*]"}
    return {
        # An implicit triflic anhydride must not bypass a competing
        # sulfonyl electrophile when the phenoxide is generated.
        "phenol triflation": {"sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]"},
        _TRIFLATE: {**shared, "competing nitrogen":
                    "[N,n;!$(N#C);!$([NH0;D3](-[CX4])(-[CX4])-S(=O)(=O)-c)]",
                    "nonphenolic OH": "[OH;!$(O-c1ccccc1)]", "sulfide": "[SX2]",
                    "enolizable carbonyl": "[CX4;!H0]C=O", "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
                    "sulfoxide": "[SX3]=O", "phenolic anhydride": "[OH].S(=O)(=O)OS"},
        _PYRROLE: {**shared, "other protic site": "[NH,NH2,OH]", "extra NH": "[nH].[nH]",
                   "tethered sulfonyl chloride": "[nH].S(=O)(=O)Cl",
                   "multiple donors": "S(=O)(=O)Cl.S(=O)(=O)[Cl,Br,F]",
                   "enolizable group": "[CX4;!H0]C=O", "terminal alkyne": "[CH]#C",
                   "Michael acceptor": "C=CC=O"},
        _ACETYL: {**shared, "other nucleophile": "[OH,N,nH,o,s,SX2]", "carbonyl on ring partner": "n.C=O",
                  "other ring nitrogen": "n.n", "sulfonyl halide": "S(=O)(=O)Cl",
                  "acid sensitive group": "[$(C(O)O),$(OC(C)(C)C),$(O[Si])]",
                  "alkene or alkyne": "C=,#C", "activated arene": "c-O"},
    }
