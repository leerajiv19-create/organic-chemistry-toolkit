"""Aromatic allyl rearrangement and separate five-membered ring closure."""

_CLAISEN = "aromatic Claisen rearrangement of an allyl aryl ether"
_CLOSURE = "ortho-allylphenol cyclization to a dihydrobenzofuran"
_STEPS = (_CLAISEN, _CLOSURE)


def _families():
    # Atom 2 starts on oxygen and becomes the terminal methylene.
    # Atom 3 forms the new aryl bond. Keep atom 1 for face enumeration.
    ipso = "[c;R1;D3;$(c1ccccc1):4]"
    ether = ipso + "(-[O;D2;+0:6]-[CH2;D2;+0:2]-[CH;D2;+0:1]=[CH2;D1;+0:3]):[cH;R1:5]"
    phenol = ipso + "(-[OH;D1;+0:6]):[c;R1;D3:5]-[CH2;D2;+0:3]-[CH;D2;+0:1]=[CH2;D1;+0:2]"
    opened = "[c:4](-[OH:6]):[cH0:5]-[CH2:3]-[CH:1]=[CH2:2]"
    yield (
        _CLAISEN,
        ether + ">>" + opened,
        phenol + ">>[c:4](-[OH0:6]-[CH2:2]-[CH:1]=[CH2:3]):[cH:5]",
        "Heat the allyl aryl ether. Thermal [3,3] rearrangement followed by rearomatization. "
        "The distal allyl carbon bonds to an open ortho carbon. Compare both ortho sites; "
        "para rearrangement and substituted allyl groups are outside this model.",
        ("C=CCOc1ccccc1",), ("C=CCc1ccccc1O",),
    )
    yield (
        _CLOSURE,
        phenol + ">>[c:4]1:[c:5]-[CH2:3]-[CH:1](-[CH3:2])-[OH0:6]-1",
        "[c;R2;$(c1ccccc1):4]1:[c;R2:5]-[CH2;R1:3]-[CH;R1:1](-[CH3:2])-[O;D2;+0;R1:6]-1>>" + opened,
        "Aluminum isopropoxide and heat. Net intramolecular hydroalkoxylation of a terminal "
        "allyl group. Check alkene migration, ester exchange and thermal stability. "
        "No face preference; enumerate faces to compare both configurations at C2.",
        ("C=CCc1ccccc1O",), ("CC1Cc2ccccc2O1",),
    )


def _restrictions():
    common = {
        "additional alkene": "C=C.C=C", "alkyne": "C#C", "charged species": "[!+0]",
        "amine or heterocyclic nitrogen": "[N,n;!$(N#C)]", "thiol": "[SH]",
        "peroxide": "OO", "acid or alcohol": "C[OH]", "epoxide": "[O;r3]",
    }
    return {
        _CLAISEN: common,
        _CLOSURE: {**common, "multiple phenols": "c[OH].c[OH]", "other carbonyl": "[C;!$(C(=O)Oc)]=O"},
    }
