"""Finite ring-forming disconnections and removable aryl oxygen handles."""

_MOM = "aryl MOM ether deprotection"
_INDOLE = "ortho-iodoaniline coupling and cyclization with a terminal alkyne"
_CYCLO = ("arylacetate cyclopropanation with 1,2-dibromoethane",
          "arylacetate cyclopropanation with 1-bromo-2-chloroethane")
_HYDANTOIN = ("hydantoin closure of a methyl alpha-ureido ester",
              "hydantoin closure of an ethyl alpha-ureido ester")
_STEPS = (_MOM, _INDOLE, *_CYCLO, *_HYDANTOIN)


def _families():
    yield (
        _MOM,
        "[c:1]-[O;D2;+0:2]-[CH2;D2:3]-[O;D2;+0:4]-[CH3:5]"
        ">>[c:1]-[OH:2].[CH2:3]=O.[OH:4]-[C:5]",
        "[c:1]-[OH;D1;+0:2]>>[c:1]-[OH0:2]COC",
        "Aqueous acid, then neutralization. Water supplies formaldehyde oxygen in the "
        "net hydrolysis. Check amine protonation, formaldehyde capture and acid sensitivity.",
        ("COCOc1ccc(OC)cc1",), ("COc1ccc(O)cc1", "C=O", "CO"),
    )
    # The terminal alkyne carbon couples to the former C-I site (C3);
    # the distal carbon becomes C2. Retain the existing aryl C-N bond.
    aniline = "[NH2;D1;+0:1]-[c;R1;$(c1ccccc1):2]:[c;R1:3]"
    alkyne = "[CH;D1;+0:4]#[C;D2;+0:5]-[#6:6]"
    indole = "[nH;R1:1]1:[c;R2;$(c1ccccc1):2]:[c;R2:3]:[cH;R1:4]:[c;R1:5]:1-[#6:6]"
    yield (
        _INDOLE, aniline + "-[I:7]." + alkyne + ">>" + indole + ".[IH:7]",
        indole + ">>" + aniline + "I." + alkyne,
        "Tandem Sonogashira coupling and 5-endo-dig cyclization, then proton transfer. "
        "HI denotes the formal acid equivalent trapped by base. Check alkyne homocoupling, "
        "coordination by ring nitrogen and incomplete closure. No isolated yield assumed.",
        ("Nc1ccccc1I", "C#Cc1ccccc1"), ("c1ccc(-c2cc3ccccc3[nH]2)cc1", "I"),
    )
    ester = "[C;D3;+0:2](=[O;D1:3])-[O;D2;+0:4]-[CX4:5]"
    core = "[c:1]-[CH2;D2;+0:6]-" + ester
    triangle = "[c:1]-[C;X4;R1:6]1(-[CH2;R1:7]-[CH2;R1:8]-1)-" + ester
    for name, x in zip(_CYCLO, ("Br", "Cl")):
        yield (
            name, core + f".[Br:9]-[CH2:7]-[CH2:8]-[{x}:10]>>" + triangle +
            f".[BrH:9].[{x}H:10]",
            triangle + f">>{core}.Br-[CH2:7]-[CH2:8]-{x}",
            "Two successive ester enolate alkylations. Primary substitution, then "
            "intramolecular 3-exo-tet closure. Two formal HX equivalents are captured by base. "
            "Check competing elimination, self-condensation and intermolecular alkylation.",
            ("COC(=O)Cc1ccccc1", "BrCC" + x), ("COC(=O)C1(c2ccccc2)CC1", "Br", x),
        )
    # Only the distal urea NH can make a five-membered ring. Acyl
    # substitution expels the original ester alkoxy group as alcohol.
    for name, alkyl, arm in zip(_HYDANTOIN, ("C", "CC"), ("[CH3:9]", "[CH2:9]-[CH3:10]")):
        chain = "[C;X4;+0;!$(C(-N)-[!#6]):3]-[NH;D2;+0:4]-[C:5](=[O:6])"
        opened = "[O;D1:1]=[C:2](-[O;D2;+0:8]-" + arm + ")-" + chain + "-[NH;D2;$(N-c):7]"
        closed = "[O;D1:1]=[C:2]1-" + chain + "-[NH0;D3;$(N-c):7]-1"
        yield (
            name, opened + ">>" + closed + ".[OH:8]-" + arm,
            closed + ">>" + opened.replace("[O;D2;+0:8]-" + arm, "O" + alkyl),
            "Base-promoted intramolecular aminolysis of the ester, then neutral workup. "
            "Check ester hydrolysis and epimerization; no preference at an enolizable site.",
            (alkyl + "OC(=O)C(C)(C)NC(=O)Nc1ccccc1",),
            ("CC1(C)NC(=O)N(c2ccccc2)C1=O", alkyl + "O"),
        )


def _restrictions():
    common = {"charged site": "[!+0]", "acyl or sulfonyl halide": "[C,S](=O)[Cl,Br,I]",
              "epoxide": "[O;r3]", "thiol": "[SH]", "isotopic H": "[#1;!0*]"}
    base = {**common, "other carbonyl": "C=O.C=O", "protic group": "[OH,NH,NH2,nH]",
            "additional halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
            "halide on ester": "C=O.[CX4][Cl,Br,I]", "terminal alkyne": "[CH]#C"}
    return {
        _MOM: {**common, "additional acid-sensitive mask": "[$(OC([CH3])([CH3])[CH3]),$(O[Si])]",
               "other acetal": "[CX4](-O)-O.[CX4](-O)-O", "imine": "C=N"},
        _INDOLE: {**common, "other amine": "[NH,NH2,nH].[NH,NH2,nH]",
                  "another reactive halide": "[Br,I].[Br,I]", "protic group": "[OH,nH]",
                  "amino alkyne": "N.C#C", "other alkyne": "C#C.C#C", "haloalkyne": "[Br,I].C#C",
                  "carbonyl": "C=O", "alkyl halide": "[CX4][Br,Cl,I]"},
        **{n: base.copy() for n in _CYCLO},
        **{n: {**common, "additional carbonyl": "C=O.C=O.C=O", "free hydroxyl": "[OH]",
               "other amino site": "[NH2,NH;!$(NC=O)]", "other alkyl halide": "[CX4][Cl,Br,I]",
               "enolizable substituted alpha site": "[CX4;H1](-NC(=O)N)-C(=O)O"} for n in _HYDANTOIN},
    }
