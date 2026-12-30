"""Two-stock acyl substitutions with formal HX before base capture."""

_PRIMARY = "acyl bromide aminolysis with a primary amine"
_SECONDARY = "acyl bromide aminolysis with a secondary amine"
_ACYL = "carboxylic anhydride formation from an acid and an acid chloride"
_CARBONATE = "mixed anhydride formation from an acid and an alkyl chloroformate"
_STEPS = (_PRIMARY, _SECONDARY, _ACYL, _CARBONATE)


def _families():
    acyl = "[C;X3;+0;$(C-[#6]):1](=[O;D1;+0:2])"
    # Explicit H counts on both sides preserve bracketed nitrogen labels.
    for name, substituents, free, bound, amine, amide in (
        (_PRIMARY, "$(N-[CX4,c])", "NH2", "NH", "CCN", "CCNC(C)=O"),
        (_SECONDARY, "$(N(-[CX4,c])-[CX4,c])", "NH", "NH0", "CNC", "CN(C)C(C)=O"),
    ):
        yield (
            name,
            acyl + f"-[Br;D1;+0:3].[{free};X3;+0;{substituents}:4]"
            f">>[C:1](=[O:2])-[{bound}:4].[BrH:3]",
            acyl + f"-!@[{bound};X3;+0;{substituents}:4]"
            f">>[C:1](=[O:2])Br.[{free}:4]",
            "Add the acyl bromide to the free amine with a hindered tertiary "
            "base under cool, dry conditions. HBr denotes the acid equivalent "
            "before capture. Check hydrolysis and alpha stereochemical stability. "
            "For haloacetyl donors check subsequent displacement and isolate the haloamide. "
            "With aminobenzoic acids compare carboxylate acylation and cyclization; "
            "the neutral acid assumes workup.",
            ("CC(=O)Br", amine), (amide, "Br"),
        )

    for name, group, chloride, product in (
        (_ACYL, "[#6]", "CCC(=O)Cl", "CC(=O)OC(=O)CC"),
        (_CARBONATE, "[O;D2;X2;+0]-[CX4]", "CCOC(=O)Cl", "CC(=O)OC(=O)OCC"),
    ):
        donor = f"[C;X3;+0;$(C-{group}):4](=[O;D1;+0:5])"
        yield (
            name,
            acyl + "-[OH;D1;+0:3]." + donor + "-[Cl;D1;+0:6]"
            ">>[C:1](=[O:2])-[OH0:3]-[C:4](=[O:5]).[ClH:6]",
            acyl + "-!@[O;D2;X2;+0:3]-!@" + donor
            + ">>[C:1](=[O:2])-[OH:3].[C:4](=[O:5])Cl",
            "Form the carboxylate with a tertiary amine base, then add the "
            "chloride cold and dry. HCl represents acid before base capture. "
            "The acid OH supplies the bridge in one mapping, without implying "
            "isotope selectivity. Use promptly; check acyl scrambling, hydrolysis "
            "and epimerization before further transfer.",
            ("CC(=O)O", chloride), (product, "Cl"),
        )


def _restrictions():
    halide = "[C,S,P](=O)[F,Cl,Br,I]"
    nh = "[NH,NH2,nH]"
    # A carbamate NH can be retained while a free amine reacts. Do not
    # count it as a second free amine, or relax the donor-side NH screen.
    active = "[NH,NH2,nH;!$(NC(=O)O[C;X4])]"
    common = {
        "charged partner": "[!+0]",
        "isotopic hydrogen": "[#1;!0*]",
        "multiple acyl or related halides": halide + "." + halide,
        "alkyl halide": "[CX4][Cl,Br,I]",
        "alkyl sulfonate": "[CX4]OS(=O)=O",
        "anhydride": "C(=O)OC(=O)",
        "thiol": "[SH]",
        "epoxide": "[O;r3]",
        "isocyanate": "N=C=O",
    }
    return {name: {
        **common,
        "additional N-H": active + "." + active,
        "N-H and acyl halide": nh + "." + halide,
        "alkyl halide": "[CX4;!$([CH2]C(=O)Br)][Cl,Br,I]",
        "multiple alkyl halides": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "competing hydroxyl": "[OH;!$(OC(=O)c1ccccc1)]",
        "multiple hydroxyls": "[OH].[OH]",
        "acid on acyl donor": "[OH].C(=O)Br",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "Michael acceptor": "C=CC(=O)",
    } if name in (_PRIMARY, _SECONDARY) else {
        **common,
        "competing N-H": nh,
        "additional hydroxyl": "[OH].[OH]",
        "hydroxyl and acyl halide": "[OH]." + halide,
    } for name in _STEPS}
