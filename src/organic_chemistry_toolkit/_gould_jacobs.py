"""N1-substituted 5-aminopyrazoles: keep each Gould–Jacobs operation separate."""

_CONDENSE = "5-aminopyrazole condensation with diethyl ethoxymethylenemalonate"
_CLOSE = "Gould-Jacobs cyclization of a pyrazolylaminomethylenemalonate"
_DECARB = "4-hydroxypyrazolopyridine-5-carboxylic acid decarboxylation"
_STEPS = (_CONDENSE, _CLOSE, _DECARB)


def _families():
    # C5 bears the amine; C4 needs an open site. N1 substitution
    # distinguishes the two ends of the pyrazole and blocks N-H closure.
    anchor = "$(c1[n;D3;R1;+0](-[CX4,c])[n;D2;R1;+0][c;R1]c1)"
    edge = f"[cH;R1:1]:[c;R1;{anchor}:2]"
    fused = f"[c;R2:1]1:[c;R2;{anchor}:2]:[n;D2;+0:3]:[cH;R1:4]:"
    ethoxy = "[O;D2;+0:10]-[CH2;D2:11]-[CH3;D1:12]"
    ethanol = "[OH:10]-[CH2:11]-[CH3:12]"
    retained = "[C;D3;+0;$(C(=O)O[CH2][CH3]):8](=[O;D1:9])"
    malonate = "[CH;D2:4]=[C;D3:5](-" + retained + ")-[C;D3:6](=[O;D1:7])-"
    enamine = edge + "-[NH;D2;+0:3]-" + malonate
    opened = "[cH:1]:[c:2]-[NH:3]-[CH:4]=[C:5](-[C:8]=[O:9])-[C:6](=[O:7])"
    ester = "CCOC(=O)C(=CNc1ccnn1CC)C(=O)OCC"
    yield (
        _CONDENSE,
        edge + "-[NH2;D1;+0:3].[CH3;D1:12]-[CH2;D2:11]-[O;D2;+0:10]-" + malonate +
        "[O;D2;+0:13]-[CH2;D2:14]-[CH3;D1:15]>>" + opened + "-[O:13]-[CH2:14]-[CH3:15]." + ethanol,
        enamine + ethoxy + ">>[cH:1]:[c:2]-[NH2:3].CCO-[CH:4]=[C:5](-[C:8]=[O:9])"
        "-[C:6](=[O:7])-[O:10]-[CH2:11]-[CH3:12]",
        "Warm the free 5-aminopyrazole with diethyl ethoxymethylenemalonate. "
        "The exocyclic amine replaces the vinyl ethoxy group. Remove ethanol before cyclization.",
        ("CCn1nccc1N", "CCOC=C(C(=O)OCC)C(=O)OCC"), (ester, "CCO"),
    )
    hydroxy = "[c:6]:1-[OH;D1;+0:7]"
    yield (
        _CLOSE,
        enamine + ethoxy + ">>[cH0:1]1:[c:2]:[nH0:3]:[cH:4]:[c:5](-[C:8]=[O:9]):"
        "[c:6]:1-[OH:7]." + ethanol,
        fused + "[c;R1:5](-" + retained + "):" + hydroxy + ">>" + opened + "OCC",
        "Heat in diphenyl ether. Net C4 closure onto one ester carbonyl releases ethanol. "
        "Draw the 4-hydroxy tautomer; a 4-oxo form is possible. Check thermal stability.",
        (ester,), ("CCOC(=O)c1cnc2c(cnn2CC)c1O", "CCO"),
    )
    yield (
        _DECARB,
        fused + "[c;R1:5](-[C;D3;+0:8](=[O;D1:9])-[OH;D1;+0:10]):" + hydroxy +
        ">>[c:1]1:[c:2]:[n:3]:[cH:4]:[cH:5]:[c:6]:1-[OH:7].[O:9]=[C:8]=[OH0:10]",
        fused + "[cH;R1:5]:" + hydroxy +
        ">>[c:1]1:[c:2]:[n:3]:[cH:4]:[cH0:5](-C(=O)O):[c:6]:1-[OH:7]",
        "Heat the free 5-carboxylic acid after hydrolysis and acidification. "
        "Net loss of CO2 next to the 4-hydroxy/4-oxo site. Check decomposition.",
        ("CCn1ncc2c(O)c(C(=O)O)cnc21",), ("CCn1ncc2c(O)ccnc21", "O=C=O"),
    )


def _restrictions():
    common = {"charged species": "[!+0]", "unprotected ring NH": "[nH]",
              "thiol": "[SH]", "peroxide": "OO", "epoxide": "[O;r3]",
              "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]"}
    return {
        _CONDENSE: {**common, "other amine": "N.N", "free hydroxyl": "[OH]"},
        _CLOSE: {**common, "other amine": "N.N", "free hydroxyl": "[OH]"},
        _DECARB: {**common, "multiple acids": "C(=O)[OH].C(=O)[OH]"},
    }
