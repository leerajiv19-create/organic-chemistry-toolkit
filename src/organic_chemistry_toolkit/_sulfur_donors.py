"""Net transfers from dimethyl disulfide and formaldehyde dithioacetal S-oxide."""

_METHYLTHIO = ("aryl bromide methylthiolation with dimethyl disulfide",
               "aryl iodide methylthiolation with dimethyl disulfide")
_FAMSO = "aromatic aldehyde condensation with FAMSO"
_STEPS = (*_METHYLTHIO, _FAMSO)


def _families():
    aryl = "[c;R1;+0;$(c1ccccc1):1]"
    # Wang, Wu & Yang, Synlett (2020), 10.1055/s-0040-1707131.
    # OH from KOH accounts for the *formal* MeSOH fragment. Do not
    # imply recovery of a stable sulfenic acid or catalyst intermediates.
    for name, halide in zip(_METHYLTHIO, ("Br", "I")):
        yield (
            name,
            aryl + f"-[{halide};D1;+0:2].[CH3;D1;+0:3]-[S;D2;+0:4]-[S;D2;+0:5]-[CH3;D1;+0:6]"
            ">>[c:1]-[S:4]-[CH3:3].[CH3:6]-[S:5]-[OH].([K+].[*-:2])",
            aryl + "-[S;D2;+0:4]-[CH3;D1;+0:3]"
            f">>[c:1]-{halide}.[CH3:3]-[S:4]-S-C",
            "Cu(OAc)2, KOH and tetrabutylammonium bromide in hot water. "
            "Assume disulfide cleavage and copper-mediated transfer of one methylthio group. "
            "KOH supplies K+ and OH for formal balance. MeSOH represents the other arm, "
            "not an isolated product. Check base sensitivity and competing dehalogenation.",
            (halide + "c1ccc(OC)cc1", "CSSC"),
            ("COc1ccc(SC)cc1", "CSO", f"[K+].[{halide}-]"),
        )

    # Only the methylene between S and S(O) is edited. The two sulfur
    # environments stay distinct and the sulfoxide keeps its configuration.
    arms = "(-[S;D2;+0:4]-[CH3;D1;+0:5])-[S;D3;+0:6](=[O;D1;+0:7])-[CH3;D1;+0:8]"
    retained = "(-[S:4]-[CH3:5])-[S:6](=[O:7])-[CH3:8]"
    aldehyde = "[CH;D2;+0;$(C-c1ccccc1):1]"
    yield (
        _FAMSO,
        aldehyde + "=[O;D1;+0:2].[CH2;D2;+0:3]" + arms
        + ">>[CH:1]=[C:3]" + retained + ".[OH2:2]",
        aldehyde + "=[C;D3;+0:3]" + arms + ">>[CH:1]=O.[CH2:3]" + retained,
        "Base-promoted condensation of an aromatic aldehyde with methyl (methylthio)methyl "
        "sulfoxide (FAMSO). Deprotonation between sulfur atoms, carbonyl addition and "
        "dehydration give a ketene dithioacetal monoxide. Stop before acidic hydrolysis. "
        "Check incomplete dehydration and aldehyde disproportionation; no E/Z preference.",
        ("O=Cc1ccccc1", "CSCS(C)=O"), ("CSC(=Cc1ccccc1)S(C)=O", "O"),
    )


def _restrictions():
    common = {
        "charged group": "[!+0]",
        "competing protic group": "[OH,NH,NH2,nH,SH]",
        "alkyl halide or epoxide": "[$([CX4][Cl,Br,I]),$([O;r3])]",
        "peroxide": "OO",
    }
    coupling = {
        **common,
        "base-sensitive carbonyl": "[C,c]=O",
        "additional reactive aryl halide": "c[Br,I].c[Br,I]",
        "additional sulfur on arene": "c.[#16]",
        "competing unsaturation": "C=,#C",
        "other heteroatom or metal": "[!#6;!#8;!#9;!#16;!#17;!#35;!#53]",
    }
    return {
        **{name: coupling.copy() for name in _METHYLTHIO},
        _FAMSO: {
            **common, "other carbonyl": "[C,c]=O.[C,c]=O",
            "additional sulfur on aldehyde": "C=O.[#16]",
            "competing unsaturation": "C=,#C",
            "unsupported heteroatom or metal": "[!#6;!#8;!#9;!#16;!#17;!#35;!#53]",
        },
    }
