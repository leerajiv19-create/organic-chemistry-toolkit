"""Explicit sulfur and formyl donors. Net substitutions, not arrow replays."""

_HALIDES = (("bromide", "Br"), ("iodide", "I"), ("chloride", "Cl"))
_S_ALKYL = tuple(f"primary alkyl {word} substitution with {donor}"
                 for word, _ in _HALIDES for donor in ("thioacetate ion", "thioacetic acid"))
_FORMYL = tuple(f"amine N-formylation with {alkyl} formate" for alkyl in ("methyl", "ethyl"))
_SULFAMIDE = "amine N-sulfamoylation with sulfamoyl chloride"
_STEPS = (*_S_ALKYL, *_FORMYL, _SULFAMIDE)


def _families():
    # Restrict the electrophile to an unhindered saturated primary or benzyl
    # site. No allylic rearrangement, vinyl displacement or alpha heteroatom.
    site = "[CH2;D2;X4;+0;$(C-[CX4]),$(C-c);!$(C-[CX4]([#6])([#6])[#6]):1]"
    acetyl = "[C;X3;+0:3](=[O;D1;+0:4])-[CH3;+0:5]"
    for i, name in enumerate(_S_ALKYL):
        atom = _HALIDES[i // 2][1]
        neutral = i % 2
        sulfur = "[SH;D1;+0:2]" if neutral else "[S;H0;D1;-1:2]"
        leaving = "[*H:6]" if neutral else "[*H0-:6]"
        yield (
            name,
            site + f"-[{atom};D1;+0:6]." + sulfur + "-" + acetyl +
            ">>[C:1]-[SH0+0:2]-[C:3](=[O:4])-[C:5]." + leaving,
            site + "-!@[S;D2;+0:2]-" + acetyl + f">>[C:1]{atom}." +
            ("[SH:2]" if neutral else "[SH0-:2]") + "-[C:3](=[O:4])-[C:5]",
            ("Deprotonate thioacetic acid with carbonate first. HX denotes formal acid "
             "before trapping. " if neutral else "Use preformed thioacetate; counterion omitted. ") +
            "Add the primary halide in dry polar aprotic solvent. SN2 sulfur capture "
            "gives a masked thiol. Check O-alkylation and elimination; chloride can be slow. "
            "Release the thiol only in a separate cleavage step.",
            ("CCC" + atom, "CC(=O)S" if neutral else "CC(=O)[S-]"),
            ("CCCSC(C)=O", atom if neutral else f"[{atom}-]"),
        )

    # Let valence supply the remaining N-H count in both directions,
    # including when both carbon neighbours are in the same ring.
    free = "[N;X3;H1,H2;+0;$(N-[CX4,c]);!$(N-[!#6]);!$(N-[C;X3,X2]):1]"
    bound = "[N;X3;H0,H1;+0;$(N-[CX4,c]);!$(N-[O,N,P]):1]"
    formyl = "[CH;D2;X3;+0:2](=[O;D1;+0:3])"
    for name, alcohol, tail in zip(_FORMYL, ("OC", "OCC"), ("[CH3:5]", "[CH2:5]-[CH3:6]")):
        yield (
            name,
            free + "." + formyl + "-[O;D2;+0:4]-" + tail +
            ">>[N:1]-[CH:2]=[O:3].[OH:4]-" + tail,
            bound + "-!@" + formyl + ">>[N:1].[CH:2](=[O:3])" + alcohol,
            "Warm a free primary or secondary amine with excess alkyl formate. "
            "Aminolysis transfers the formyl carbon and carbonyl oxygen, releasing "
            "the corresponding alcohol. Aromatic amines may react slowly.",
            ("CCN", "O=C" + alcohol), ("CCNC=O", alcohol),
        )
    donor = "[S;D4;+0:2](=[O;D1;+0:3])(=[O;D1;+0:4])-[NH2;D1;+0:5]"
    yield (
        _SULFAMIDE,
        free + ".[Cl;D1;+0:6]-" + donor + ">>[N:1]-" + donor + ".[ClH:6]",
        bound + "-!@" + donor + ">>[N:1].Cl-" + donor,
        "Add one equivalent of sulfamoyl chloride to the free amine with a separate "
        "tertiary base under dry conditions. Formal HCl before trapping. Check "
        "hydrolysis and further sulfamoylation; no O/N preference modeled.",
        ("CNC", "NS(=O)(=O)Cl"), ("CN(C)S(N)(=O)=O", "Cl"),
    )


def _restrictions():
    common = {
        "free OH": "[OH]", "epoxide": "[O;r3]", "anhydride": "C(=O)OC(=O)",
        "acyl halide": "C(=O)[F,Cl,Br,I]", "aldehyde or ketone": "[$([#6]C(=O)[#6]),$([#6][CH]=O)]",
        "activated alkene": "C=C-C(=O)", "isotopic hydrogen": "[#1;!0*]",
        "sulfonate leaving group": "[CX4]OS(=O)=O",
    }
    halide = "[CX4][Cl,Br,I]"
    alkyl = {
        **common, "multiple alkyl halides": halide + "." + halide,
        "competing sulfur": "[$([SX2;!$(SC=O)]),$(S(=O)(=O)Cl)]",
        "competing nitrogen": "[NH,NH2,nH,nX2,$([NX3;!$(NC=O)])]",
        "additional charge": "[!+0;!$([S-]C(=O)C)]",
        "thioester or thioacid on halide": "C(=O)S." + halide,
    }
    amine = {
        **common, "alkyl halide": halide, "charged site": "[!+0]",
        "thiol": "[SH]", "other NH": "[NH,NH2,nH].[NH,NH2,nH]",
        "other ester": "[#6]C(=O)O[#6]", "thioester": "C(=O)S",
        "acetal-like amine": "N[CX4][O,N,S]",
    }
    return {
        **{name: alkyl.copy() for name in _S_ALKYL},
        **{name: {**amine, "sulfonyl halide": "S(=O)(=O)[Cl,Br]",
                  "formate on amine": "[CH](=O)O.[NH,NH2]"} for name in _FORMYL},
        _SULFAMIDE: {**amine, "additional sulfonyl halide": "[S;!$(S[NH2])](=O)(=O)[Cl,Br]"},
    }
