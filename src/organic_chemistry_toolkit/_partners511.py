"""Conditional O-acylation and S-benzylation with explicit donors."""

_CARB = "phenol O-carbamoylation with a dialkylcarbamoyl chloride"
_BENZYL = "S-benzylation of a beta-thiol amino acid with benzyl bromide"
_SECONDARY = "aryl thiolate displacement of an acyclic secondary bromide"
_OPEN = "phenoxide opening of an unsubstituted aziridinium ring"
_STEPS = (_CARB, _BENZYL, _SECONDARY, _OPEN)


def _families():
    amine = "[N;D3;+0;$(N([CX4])([CX4])[CX4]):1]-[CH2;R0:2]-[CH2;R0:3]"
    ion = "[N+;D4;$(N([CX4])([CX4])([CX4])[CX4]):1]1-[CH2;R1:2]-[CH2;R1:3]-1"
    yield (
        _OPEN,
        ion + ".[OH;D1;$(Oc1ccccc1):4]>>[N;+0:1]-[CH2:2]-[CH2:3]-[OH0:4]",
        amine + "-[O;D2;$(Oc1ccccc1):4]>>[N+:1]1-[CH2:2]-[CH2:3]-1.[OH:4]",
        "External base supplies phenoxide; conjugate acid and counterion omitted. "
        "For a haloamine, use tethered amine displacement first. Compare halide "
        "return, both ring carbons, hydrolysis, further alkylation and possible "
        "amide or carbamate N capture. No preference or unique atom origin assumed.",
        ("C[N+]1(C)CC1", "Oc1ccccc1"), ("CN(C)CCOc1ccccc1",),
    )
    # Keep both carbon neighbors in the same order on each side of the cut.
    methyl = "[CH3;D1:1]"
    chain = "[CX4;H2,H3;!$(C-[!#6]):3]"
    site = "[C@H;R0;D3:2]"
    thiol = "$(Sc1ccccc1),$(Sc1nc2ccccc2[nH]1)"
    bromide = methyl + "-" + site + "(-[Br:4])-" + chain
    sulfide = methyl + f"-[C@@H;R0;D3:2](-[SH0;D2;{thiol}:5])-" + chain
    yield (
        _SECONDARY,
        bromide + f".[SH;D1;{thiol}:5]>>[CH3:1]-[C@@H:2](-[SH0:5])-[C:3].[BrH:4]",
        sulfide + ">>[CH3:1]-[C@H:2](-Br)-[C:3].[SH:5]",
        "Use a mild base in polar aprotic solvent to generate thiolate. Model "
        "backside displacement with inversion. Compare E2, disulfide formation "
        "and benzimidazole N capture from the thiol/thione system. Only S capture "
        "is shown; no preference. HBr is formal before base capture.",
        ("CC(Br)CC", "Sc1ccccc1"), ("CCC(C)Sc1ccccc1", "Br"),
    )
    carbonyl = "[C;D3;+0;$(C(=O)N([CX4])[CX4]):2]"
    phenol = "$(Oc1ccccc1)"
    yield (
        _CARB,
        f"[OH;D1;{phenol}:1].{carbonyl}-[Cl:3]>>[OH0:1]-[C:2].[ClH:3]",
        f"[O;D2;{phenol}:1]-!@{carbonyl}>>[OH:1].[C:2]Cl",
        "Form the phenoxide with base, then add the dialkylcarbamoyl chloride "
        "under dry conditions. Check hydrolysis and transient acylation of "
        "tertiary amines. Formal HCl is captured by base.",
        ("Oc1ccccc1", "CN(C)C(=O)Cl"), ("CN(C)C(=O)Oc1ccccc1", "Cl"),
    )
    sulfur = "$(S-[CX4]-[CH]([NH2])-C(=O)[OH])"
    benzyl = "[CH2;D2;R0;$(C-c1ccccc1):2]"
    yield (
        _BENZYL,
        f"[SH;D1;{sulfur}:1].{benzyl}-[Br:3]>>[SH0:1]-[CH2:2].[BrH:3]",
        f"[S;D2;{sulfur}:1]-{benzyl}>>[SH:1].[CH2:2]Br",
        "Use buffered mildly basic conditions to provide thiolate while keeping "
        "most amino groups protonated. Add limiting benzyl bromide. Check N and "
        "carboxylate O capture, disulfide formation and overalkylation. Only the "
        "S branch is shown, without a preference. Neutral workup; formal HBr.",
        ("NC(CS)C(=O)O", "BrCc1ccccc1"), ("NC(CSCc1ccccc1)C(=O)O", "Br"),
    )


def _restrictions():
    common = {
        "charged atom": "[!+0]", "explicit hydrogen": "[#1]",
        "epoxide or peroxide": "[$([O;r3]),$(OO)]", "other OH": "[OH].[OH]",
        "sulfonyl halide": "S(=O)[F,Cl,Br,I]", "activated alkene": "C=C-C=O",
    }
    return {
        _OPEN: {
            **{k: v for k, v in common.items() if k != "charged atom"},
            "other charge": "[!+0;!$([N+]1CC1)]", "multiple charges": "[!+0].[!+0]",
            "functionalized ion": "[N+].[!#6]", "ion on phenol": "[N+].[OH]",
            "other nucleophile": "[SH,nH,NH2,$([NH;!$(NC=O)]),$([N;H0;+0;!$(NC=O)])]",
            "alkyl halide": "[CX4][Br,Cl,I]", "acyl halide": "C(=O)[F,Cl,Br,I]",
            "sulfonate": "OS(=O)=O",
        },
        _SECONDARY: {
            **common, "other alkyl halide": "[CX4][Br,Cl,I].[CX4][Br,Cl,I]",
            "reactive acyl group": "C(=O)[F,Cl,Br,I]", "other thiol": "[SH].[SH]",
            "other nucleophile": "[OH,NH,NH2]", "alkyl halide on thiol": "[SH].[CX4]Br",
            "other ring NH": "[nH;!$(n1c([SH])nc2ccccc12)]",
            "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        },
        _CARB: {
            **common, "protic competitor": "[NH,NH2,nH,SH]",
            "hydroxy donor": "C(=O)Cl.[OH]", "extra carbonyl halide": "C(=O)Cl.C(=O)Cl",
            "alkyl halide": "[CX4][Cl,Br,I]", "other acyl halide": "C(=O)[F,Br,I]",
        },
        _BENZYL: {
            **common, "other sulfur": "[#16].[#16]", "other nitrogen": "[#7].[#7]",
            "additional carbonyl": "C=O.C=O", "other alkyl halide": "[CX4][Br,Cl,I].[CX4][Br,Cl,I]",
            "functionalized benzyl donor": "[CX4]Br.[#7,#16,OH,$(C=O)]",
            "halogenated amino acid": "[NH2].[CX4][Br,Cl,I]",
        },
    }
