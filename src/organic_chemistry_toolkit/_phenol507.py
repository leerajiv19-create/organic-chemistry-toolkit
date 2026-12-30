"""Formal Reimer–Tiemann stages, including the water-derived oxygen."""

_INSTALL = "Reimer-Tiemann phenol dichloromethylation"
_RELEASE = "Reimer-Tiemann dichloromethyl hydrolysis with water"
_STEPS = (_INSTALL, _RELEASE)


def _families():
    site = ";R1;+0;$(c1c([OH])cccc1),$(c1ccc([OH])cc1):1]"
    aryl = "[cH0" + site
    dichloride = aryl + "-[CH;D3;+0:2](-[Cl;D1:3])-[Cl;D1:4]"
    yield (
        _INSTALL,
        "[cH" + site + ".[CH;D3;+0:2](-[Cl;D1:3])(-[Cl;D1:4])-[Cl;D1:5]"
        ">>[cH0:1]-[CH:2](-[Cl:3])-[Cl:4].[ClH:5]",
        dichloride + ">>[cH:1].[CH:2](-[Cl:3])(-[Cl:4])Cl",
        "Chloroform and aqueous base. Phenoxide traps dichlorocarbene; compare "
        "open ortho and para sites and O capture. Neutral dichloromethylphenol "
        "is a bookkeeping intermediate before hydrolysis, not an isolation claim. "
        "HCl is an acid equivalent trapped by base; hydrogen exchange is unresolved.",
        ("Oc1ccc(C)cc1", "ClC(Cl)Cl"), ("Cc1ccc(O)c(C(Cl)Cl)c1", "Cl"),
    )
    yield (
        _RELEASE, dichloride + ".[OH2;D0;+0:5]>>[c:1]-[CH:2]=[O:5].[ClH:3].[ClH:4]",
        aryl + "-[CH;D2:2]=[O;D1:5]>>[c:1]-[CH:2](Cl)Cl.[OH2:5]",
        "Continue aqueous hydrolysis, then acidify to restore the phenol. Water "
        "supplies the aldehyde oxygen in this net map. Oxygen exchange is possible. "
        "Two formal HCl equivalents are neutralized by base. Check disproportionation.",
        ("Cc1ccc(O)c(C(Cl)Cl)c1", "O"), ("Cc1ccc(O)c(C=O)c1", "Cl", "Cl"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "competing nucleophile": "[N,n,S,s]", "alkene or alkyne": "C=,#C",
        "carbonyl": "C=O", "additional hydroxyl": "[OH].[OH]",
        "peroxide or epoxide": "[$(OO),$([O;r3])]", "other alkyl halide": "[CX4][Br,I]",
    }
    return {
        _INSTALL: {**common, "alkyl chloride on substrate": "c.[CX4]Cl"},
        _RELEASE: {**common, "additional alkyl chloride": "[CX4]Cl.[CX4]Cl",
                   "mixed water feed": "[OH2].[*]"},
    }
