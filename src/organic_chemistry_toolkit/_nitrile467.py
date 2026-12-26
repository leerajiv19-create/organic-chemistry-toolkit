"""Ordered Strecker transfers and conditional carbamate-compatible hydrogenation."""

_ADDITION = "Strecker hemiaminal formation with a secondary amine"
_CAPTURE = "Strecker hemiaminal dehydration and capture with HCN"
_REDUCE = "nitrile hydrogenation with an alkyl carbamate spectator"
_STEPS = (_ADDITION, _CAPTURE, _REDUCE)


def _families():
    carbonyl = "[CX3;+0;!$(C-[!#6]):1]=[O;D1;+0:2]"
    amine = "[NH;D2;+0;$(N(-[CX4])-[CX4]):3]"
    # Only the new C-N bond must be acyclic. Either partner can be cyclic.
    bound = "-!@[N;D3;+0;$(N(-[CX4])(-[CX4])-[CX4]):3]"
    center = "[C@;X4;+0;!$(C(-[!#6])(-[!#6])-[!#6]):1]"
    intermediate = center + "(-[OH;D1;+0:2])" + bound
    yield (
        _ADDITION, carbonyl + "." + amine + ">>[C:1](-[OH:2])-[NH0:3]",
        intermediate + ">>[C:1]=[OH0:2].[NH:3]",
        "Secondary dialkylamine addition to an aldehyde or ketone with proton transfer "
        "to oxygen. Reversible in situ hemiaminal for immediate Strecker trapping; "
        "isolation, facial preference and conversion are not assumed.",
        ("CCC=O", "C1CCNC1"), ("CCC(O)N1CCCC1",),
    )
    # The iminium loses local configuration. HCN supplies both the C/N
    # fragment and the formal second proton of water, not a free CN- feed.
    hcn = "[CH;D1;+0:4]#[N;D1;+0:5]"
    product = ("[C@;X4;+0;!$(C(-[!#6])-[!#6]):1]"
               "(-[C;D2;+0:4]#[N;D1;+0:5])" + bound)
    yield (
        _CAPTURE, intermediate + "." + hcn +
        ">>[C:1](-[CH0:4]#[N:5])-[NH0:3].[OH2:2]",
        product + ">>[C:1](-O)-[NH0:3].[CH:4]#[N:5]",
        "Net buffered Strecker capture. Proton transfer and water loss give a planar "
        "iminium; cyanide from HCN dissociation attacks carbon. Check enamine formation, "
        "cyanohydrin competition and reversible addition. No face assigned.",
        ("CC(C)(O)N(C)C", "C#N"), ("CC(C)(C#N)N(C)C", "O"),
    )
    # Grouped SMARTS require a spectator on the same substrate, without
    # assuming a particular distance or path from it to the nitrile.
    spectator = ".[C;$(" + _CARBAMATE + "):3])"
    nitrile = "([C;D2;+0;$(C-[#6]):1]#[N;D1;+0:2]" + spectator
    reduced = "([CH2;D2;+0;$(C-[#6]):1]-[NH2;D1;+0:2]" + spectator
    yield (
        _REDUCE, nitrile + ">>([CH2:1]-[NH2:2].[C:3])",
        reduced + ">>([CH0:1]#[NH0:2].[C:3])",
        "Screen mild H2/Raney Ni in ammoniacal alcohol (net two H2), then filter "
        "and isolate the free base without acid. Assume surface imine reduction with "
        "Boc, methyl or ethyl carbamate retained. Check secondary amine formation, "
        "catalyst binding and carbamate survival; selectivity is conditional.",
        ("CC(C)(C)OC(=O)N1CCC(C#N)CC1",), ("CC(C)(C)OC(=O)N1CCC(CN)CC1",),
    )


_CARBAMATE = "C(=O)([NX3])O[CH3,$([CH2][CH3]),$(C([CH3])([CH3])[CH3])]"


def _restrictions():
    common = {"charged species": "[!+0]", "epoxide or peroxide": "[$([O;r3]),$(OO)]",
              "isotopic hydrogen": "[#1;!0*]"}
    oxo = "[CX3;!$(C-[!#6])]=O"
    free = "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]"
    strecker = {
        **common, "reactive halide": "[$(C(=O)[F,Cl,Br,I]),$([CX4][Cl,Br,I]),$(S(=O)(=O)Cl)]",
        "free acid or thiol": "[$([OH]C=O),SH]", "imine": "C=N",
        "activated acyl donor": "[$(C(=O)OC=O),$(N=C=O)]",
    }
    return {
        _ADDITION: {**strecker, "multiple carbonyl sites": oxo + "." + oxo,
                    "multiple amines": free + "." + free, "amino carbonyl": free + "." + oxo,
                    "conjugated acceptor": "C=C-C=O", "free hydroxyl": "[OH]"},
        _CAPTURE: {**strecker, "free amine": free, "competing carbonyl": oxo,
                   "other hydroxyl": "[OH].[OH]"},
        _REDUCE: {**common, "unsupported element or labile halide": "[!#6;!#7;!#8;!#9]",
                  "other carbonyl": "[C;!$(" + _CARBAMATE + ")]=O",
                  "other nitrogen": "[#7;!$(N#C);!$(NC(=O)O);!$(N([CX4])([CX4])[CX4])]",
                  "multiple nitriles": "C#N.C#N", "unsaturation": "[$(C=C),$(C#C)]",
                  "benzylic heteroatom": "c[CX4][N,O]", "N-O or N-N bond": "N[O,N]",
                  "oxygen heteroarene": "o"},
    }
