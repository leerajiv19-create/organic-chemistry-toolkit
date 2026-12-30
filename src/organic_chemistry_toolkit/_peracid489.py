"""Single-oxygen transfers with explicit peroxyacid and acid coproduct."""

_FIRST, _SECOND = _STEPS = ("sulfide to sulfoxide with a peroxyacid",
                            "sulfoxide to sulfone with a peroxyacid")


def _families():
    donor = "[OH;D1;+0:3]-[O;D2;+0:4]-[C;D3;+0:5](=[O;D1;+0:6])-[#6:7]"
    acid = "[OH:4]-[C:5](=[O:6])-[*:7]"
    for name, degree, retained, source, product in (
        (_FIRST, 2, "", "CCSC", "CCS(C)=O"),
        (_SECOND, 3, "(=[O:2])", "CCS(C)=O", "CCS(C)(=O)=O"),
    ):
        sulfur = f"[S;X{degree};H0;+0;$(S(-[#6])-[#6]);!$(SC=[O,S]):1]"
        yield (
            name, sulfur + retained + "." + donor + ">>[S:1]" + retained + "=[OH0:3]." + acid,
            None,
            "One oxygen transfer from the supplied peroxyacid, then separate its carboxylic acid. "
            "The terminal oxygen transfers to sulfur. Check oxidation of basic ring nitrogen and "
            "other sensitive sites. " + (
                 "Limit oxidant and monitor overoxidation. Compare thiazole oxidation "
                 "and check sulfonate hydrolysis. No sulfur face preference."
                if name == _FIRST else "This step needs a further portion of oxidant."),
            (source, "OOC(=O)c1cccc(Cl)c1"), (product, "O=C(O)c1cccc(Cl)c1"),
        )


def _restrictions():
    return {name: {
        "charge": "[!+0]",
        "additional sulfur": (
            "[#16;!$(s1cncc1);!$(S(=O)(=O)(O[CX4])-[#6])]."
            "[#16;!$(s1cncc1);!$(S(=O)(=O)(O[CX4])-[#6])]"
            if name == _FIRST else "[#16].[#16]"),
        "multiple sulfur spectators": "[#16].[#16].[#16]",
        "sulfur on oxidant": "OO.[#16]",
        "peroxide on sulfur substrate": "[#16].OO", "multiple peroxide bonds": "OO.OO",
        "isotopic hydrogen": "[#1;!0*]", "thioimine or thiocarbonate": "S-C=[N,S]",
        "competing amine": "[NX3;!$(NC=O);!$(NS(=O)=O)]", "alkene or alkyne": "C=,#C",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "reactive acyl derivative": "C(=O)[Cl,Br,I]", "phenol": "c[OH]",
        "sensitive group": "[$(C(O)O),$(O[Si]),$([O;r3]),o]",
    } for name in _STEPS}
