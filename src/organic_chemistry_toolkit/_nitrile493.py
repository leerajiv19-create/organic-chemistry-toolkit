"""Net nitrile formation and capture, with explicit donor identities."""

_HCN = "activated chloroazine cyanation with formal HCN"
_ION = "activated chloroazine substitution with cyanide ion"
_THIO = "nitrile addition of hydrogen sulfide to a primary thioamide"
_RING = "nitrile condensation with cysteamine to a thiazoline"
_DECARB = "decarboxylation of an alpha-cyano acid"
_STEPS = (_HCN, _ION, _THIO, _RING, _DECARB)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    site = _activated_ipso(*_AZINE_SITES)
    for name, carbon, leaving, donor, residue in (
        (_HCN, "CH;+0", "ClH", "C#N", "Cl"),
        (_ION, "C-;H0", "Cl-", "[C-]#N", "[Cl-]"),
    ):
        yield (
            name, site + "-[Cl;D1;+0:2].[" + carbon + ";D1:3]#[N;D1;+0:4]"
            ">>[c:1]-[CH0;+0:3]#[N:4].[" + leaving + ":2]",
            site + "-[C;D2;+0:3]#[N;D1;+0:4]>>[c:1]Cl.[" + carbon + ":3]#[N:4]",
            "Net carbon attack by cyanide at a chloride ortho or para to azine nitrogen. "
            "Compare all activated chlorides and check competing substitution. "
            + ("HCN represents the recorded donor before base activation; HCl denotes "
               "the acid equivalent captured by base." if name == _HCN else
               "The counterion is omitted on both sides; chloride leaves as an anion."),
            ("Clc1ccncc1", donor), ("N#Cc1ccncc1", residue),
        )
    nitrile = "[C;D2;+0;$(C-[#6]):1]#[N;D1;+0:2]"
    yield (
        _THIO, nitrile + ".[SH2;D0;+0:3]>>[C:1](-[NH2:2])=[SH0:3]",
        "[C;D3;+0;$(C-[#6]):1](-[NH2;D1;+0:2])=[S;D1;+0:3]"
        ">>[C:1]#[NH0:2].[SH2:3]",
        "Net hydrosulfide addition to a nitrile, proton transfers and tautomerization "
        "to the neutral thioamide. S denotes hydrogen sulfide, not elemental sulfur. "
        "Check hydrolysis, competing sites and incomplete conversion.",
        ("CCC#N", "S"), ("CCC(N)=S",),
    )
    yield (
        _RING, nitrile + ".[NH2;D1;+0:3]-[CH2;D2:4]-[CH2;D2:5]-[SH;D1;+0:6]"
        ">>[C:1]1=[NH0:3]-[CH2:4]-[CH2:5]-[SH0:6]-1.[NH3:2]",
        "[C;D3;+0;$(C-[#6]):1]1=[N;D2;+0:3]-[CH2;D2:4]-[CH2;D2:5]-[S;D2;+0:6]-1"
        ">>[C:1]#N.[NH2:3]-[CH2:4]-[CH2:5]-[SH:6]",
        "Net cysteamine addition and ring closure with ammonia loss. The ring nitrogen "
        "and sulfur come from cysteamine. Check competing thiol oxidation, hydrolysis "
        "and substitution at activated aryl halides.",
        ("N#Cc1ccccc1", "NCCS"), ("c1ccccc1C1=NCCS1", "N"),
    )
    yield (
        _DECARB,
        "[CH;D3;+0;$(C-[CX4,c]):1](-[C:2]#[N:3])-[C:4](=[O:5])-[OH;D1;+0:6]"
        ">>[CH2:1]-[C:2]#[N:3].[C:4](=[O:5])=[OH0:6]",
        "[CH2;D2;+0;$(C-[CX4,c]):1]-[C:2]#[N:3]>>[CH:1](-[C:2]#[N:3])C(=O)O",
        "Heat the free alpha-cyano acid. Net loss of CO2 and protonation gives a "
        "methylene; the original alpha configuration is lost. Check nitrile hydrolysis. "
        "An ester needs a separate hydrolysis step.",
        ("CC(C#N)C(=O)O",), ("CCC#N", "O=C=O"),
    )


def _restrictions():
    from ._advanced_families import _AZINE_SITES

    activated = "[c;" + ",".join(f"$({site})" for site in _AZINE_SITES) + "]"
    common = {
        "isotopic hydrogen": "[#1;!0*]", "alkyl halide": "[CX4][Cl,Br,I]",
        "activated donor": "[$(C(=O)[F,Cl,Br,I]),$(S(=O)(=O)[F,Cl,Br,I]),$(C(=O)OC=O)]",
        "epoxide or peroxide": "[$([O;r3]),$(OO)]", "Michael acceptor": "C=C-C(=O)",
        "aldehyde or ketone": "[CX3;!$(C-[!#6])]=O", "thiocarbonyl": "C=S",
        "free acid": "C(=O)[OH]", "activated sulfonate": "[CX4]OS(=O)=O",
    }
    cyanation = {**common, "free thiol": "[SH]", "free hydrazine": "[NH2]-N",
                 "other activated halide": "[F,Br,I]-" + activated}
    capture = {**common, "charge": "[!+0]", "conjugated nitrile": "C=CC#N",
               "activated haloazine": "[F,Cl,Br,I]-" + activated,
               "acyl cyanide": "C(=O)C#N", "second nitrile": "C#N.C#N",
               "thiol on nitrile": "[SH].C#N", "disulfide": "SS"}
    return {
        _HCN: {**cyanation, "charge": "[!+0]"},
        _ION: {**cyanation, "other charge": "[!+0;!$([C-;D1]#N)]"},
        _THIO: capture,
        _RING: {**capture, "ester": "[#6]C(=O)O[#6]", "other free amine": "[NH2,NH;!$(N[C,S]=O)].C#N"},
        _DECARB: {"charge": "[!+0]", "multiple acids": "C(=O)[OH].C(=O)[OH]",
                  "isotopic hydrogen": "[#1;!0*]", "multiple nitriles": "C#N.C#N"},
    }
