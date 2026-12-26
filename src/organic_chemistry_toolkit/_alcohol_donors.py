"""Single net O-acyl transfers from explicit stock donors."""

_ACETYL = "alcohol acetylation with acetic anhydride"
_CARBONATE = "alcohol coupling with chloroformate"
_PHENOL_CARBONATE = "phenol coupling with alkyl chloroformate"
_STEPS = (_ACETYL, _CARBONATE, _PHENOL_CARBONATE)


def _families():
    # Keep methanol, primary and secondary alcohols in one competition.
    # No exchange at the carbinol carbon; exclude hemiacetals and halohydrins
    # with halogen on the OH-bearing carbon itself.
    site = "[CX4;+0;!H0;!$(C(-O)-[!#6;!#1]):1]-"
    alcohol = site + "[OH;D1;+0:2]"
    carbonyl = "[C;X3;H0;+0:3](=[O;D1;+0:4])"
    ester = site + "[O;D2;+0:2]-!@" + carbonyl
    product = "[C:1]-[OH0:2]-[C:3](=[O:4])"
    reverse = ">>[C:1]-[OH:2].[C:3](=[O:4])"
    conditions = (
        "One equivalent of donor, dry pyridine, 0 °C to room temperature. "
        "Net alcohol O attack at the acyl carbon; retain the alcohol C–O bond. "
        "Diol sites are unranked; further reaction can compete. "
    )
    acetyl = carbonyl + "-[CH3;D1;+0:5]"
    yield (
        _ACETYL,
        alcohol + ".[O;D2;+0:6](" + acetyl +
        ")-[C;X3;+0:7](=[O;D1;+0:8])-[CH3;D1;+0:9]>>" +
        product + "-[CH3:5].[OH:6]-[C:7](=[O:8])-[CH3:9]",
        ester + "-[CH3;D1;+0:5]" + reverse + "(-[CH3:5])OC(=O)C",
        conditions + "Acetate leaves; show acetic acid after workup. Reverse "
        "supplies an unlabeled leaving acetate.",
        ("CCCO", "CC(=O)OC(C)=O"), ("CCCOC(C)=O", "CC(=O)O"),
    )
    # Acyclic carbonate link only. Both orientations of a dialkyl carbonate
    # are valid proposals; the supplied stock determines which can replay.
    tail = "-!@[O;D2;+0:5]-[CX4,c;+0:6]"
    yield (
        _CARBONATE,
        alcohol + "." + carbonyl + "(-[Cl;D1;+0:7])" + tail +
        ">>" + product + "-[O:5]-[*:6].[ClH:7]",
        ester + tail + reverse + "(Cl)-[O:5]-[*:6]",
        conditions + "Chloride leaves; HCl represents the acid equivalent "
        "trapped by base. Check diol cyclization. Reverse assumes unlabeled Cl.",
        ("CCO", "COC(=O)Cl"), ("CCOC(=O)OC", "Cl"),
    )
    phenyl = "[c;+0;$(c1ccccc1):1]-"
    alkoxy = "-!@[O;D2;+0:5]-[CX4;+0;!H0;!$(C(-O)-[!#6;!#1]):6]"
    yield (
        _PHENOL_CARBONATE,
        phenyl + "[OH;D1;+0:2]." + carbonyl + "(-[Cl;D1;+0:7])" + alkoxy +
        ">>[c:1]-[OH0:2]-[C:3](=[O:4])-[O:5]-[C:6].[ClH:7]",
        phenyl + "[O;D2;+0:2]-!@" + carbonyl + alkoxy +
        ">>[c:1]-[OH:2].[C:3](=[O:4])(Cl)-[O:5]-[C:6]",
        "Assume dry conditions with pyridine or a tertiary amine to capture HCl. "
        "Phenolic oxygen attacks the chloroformate carbonyl. The alkoxy group "
        "stays attached; HCl denotes the acid equivalent trapped by base. "
        "Reverse assumes unlabeled chloride. No conversion preference assigned.",
        ("Oc1ccccc1", "CCOC(=O)Cl"), ("CCOC(=O)Oc1ccccc1", "Cl"),
    )


def _restrictions():
    common = {
        "competing N-H or S-H": "[$([NH,NH2;!$(NC=O)]),nH,SH]",
        "other hydroxyl": "[OH;!$(O-[CX4])]",
        "tertiary alcohol": "[OH]-[CX4;H0]",
        "hemiacetal or related site": "[OH]-[CX4]-[!#6;!#1]",
        "more than two hydroxyls": "[OH].[OH].[OH]",
        "charged nucleophile": "[O-,S-,N-]",
        "organometallic": "[#6]-[Li,Mg,Zn]",
    }
    return {
        _PHENOL_CARBONATE: {
            "additional hydroxyl": "[OH].[OH]",
            "competing nitrogen or sulfur": "[$([N;!$(N#C)]),n,SH]",
            "charged site": "[!+0]",
            "additional acyl halide": "C(=O)[Cl,Br,I].C(=O)[Cl,Br,I]",
            "hydroxyl on acyl donor": "[OH].C(=O)[Cl,Br,I]",
            "competing electrophile": "[$([CX4][Cl,Br,I]),$([O;r3]),$(S(=O)(=O)[Cl,Br])]",
            "organometallic": common["organometallic"],
        },
        _ACETYL: {**common, "acyl halide": "C(=O)[F,Cl,Br,I]"},
        _CARBONATE: {
            **common,
            "alcohol and acyl chloride on same partner": "[OH].C(=O)Cl",
            "multiple acyl chlorides": "C(=O)Cl.C(=O)Cl",
        },
    }
