"""Alcohol carbonates and two-partner C–N and C–S bond formations."""


def _advanced_families():
    # Keep the alcohol oxygen. Require the whole unsubstituted auxiliary on
    # removal so a substituent on its aromatic ring cannot silently disappear.
    alcohol = "[$([CH2;X4;+0]-[CX4;+0]):1]-[OH;D1;+0:2]"
    carbonate = "[$([CH2;X4;+0]-[CX4;+0]):1]-[O;X2;+0:2]-C(=O)O"
    for group, tail, query, removal in (
        ("Cbz", "Cc1ccccc1", "[CH2]c1[cH][cH][cH][cH][cH]1",
         "Hydrogenolysis over Pd/C; check competing reductions"),
        ("Fmoc", "CC1c2ccccc2-c2ccccc21",
         "[CH2][CH]1c2[cH][cH][cH][cH]c2-c2[cH][cH][cH][cH]c21",
         "Piperidine-promoted elimination; check base sensitivity"),
    ):
        install = alcohol + ">>[C:1][O:2]C(=O)O" + tail
        remove = carbonate + query + ">>[C:1][OH:2]"
        protected = ("CCOC(=O)O" + tail,)
        yield (
            group + " alcohol protection", install, remove,
            group + " chloride and base; primary alcohol with saturated adjacent carbon. "
            "Chloroformate treated as a reagent.",
            ("CCO",), protected,
        )
        yield (
            group + " alcohol deprotection", remove, install,
            removal + ". Primary alkyl carbonate only; decarboxylation releases the alcohol.",
            protected, ("CCO",),
        )

    # Amine addition to the central carbon, then proton transfer. The aryl
    # versus alkyl constraint fixes which nitrogen came from which partner.
    for product, donor, atom in (("urea", "isocyanate", "O"), ("thiourea", "isothiocyanate", "S")):
        end = f"[{atom};X1;+0:3]"
        yield (
            "aryl alkyl " + product + " formation",
            f"[N;X2;+0;$(N-c):1]=[C;X2;+0:2]={end}.[NH2;D1;+0;$(N-[CX4]):4]"
            f">>[NH:1][C:2](=[{atom}:3])[NH:4]",
            f"[NH;D2;+0;$(N-c):1]-!@[C;X3;+0:2](={end})-!@[NH;D2;+0;$(N-[CX4]):4]"
            f">>[N:1]=[C:2]=[{atom}:3].[NH2:4]",
            f"Aryl {donor} plus primary alkylamine under dry conditions; check competing nucleophiles.",
            (atom + "=C=Nc1ccccc1", "CCN"),
            (f"CCNC(={atom})Nc1ccccc1",),
        )

    yield (
        "diaryl sulfide coupling",
        "[c;+0:1]-[Br;X1;+0].[SH;D1;+0;$(S-c):2]>>[c:1]-[S:2]",
        "[c;+0:1]-!@[S;X2;+0:2]-[c;+0:3]>>[c:1]Br.[SH:2]-[c:3]",
        "Copper catalyst, ligand and base; aryl bromide and arenethiol. "
        "Disulfide formation can compete; either disconnection is a proposal.",
        ("Brc1ccccc1", "Sc1ccccc1"), ("c1ccc(Sc2ccccc2)cc1",),
    )


def _advanced_restrictions():
    amine = "[NX3;!H0;+0;!$(N[C,S,P]=[O,S])]"
    competitors = {
        "free amine": amine, "free thiol": "[SH]", "multiple hydroxyls": "[OH].[OH]",
        "acyl chloride": "C(=O)Cl",
    }
    addition = {
        "competing hydroxy group": "[OH]", "free thiol": "[SH]",
        "multiple amines": f"{amine}.{amine}",
        "multiple heterocumulenes": "N=C=[O,S].N=C=[O,S]",
        "amine on electrophile": f"N=C=[O,S].{amine}",
        "acyl chloride": "C(=O)Cl",
    }
    fmoc = "C(=O)OCC1c2ccccc2-c2ccccc21"
    return {
        "Cbz alcohol protection": competitors.copy(),
        "Fmoc alcohol protection": competitors.copy(),
        "Cbz alcohol deprotection": {
            "unsaturation": "[$(C=C),$(C#C)]", "nitro group": "[N+](=O)[O-]",
            "benzyl ether or N-benzyl group": "[C;X4][O,N][CH2]c",
            "benzyl ester or carbamate": "[#6,N]C(=O)O[CH2]c",
            "aryl bromide or iodide": "c[Br,I]", "multiple benzyl carbonates": "OC(=O)OCc.OC(=O)OCc",
        },
        "Fmoc alcohol deprotection": {
            "multiple fluorenylmethyl masks": f"{fmoc}.{fmoc}",
            "Michael acceptor": "C=CC(=O)", "acyl chloride": "C(=O)Cl",
        },
        "aryl alkyl urea formation": addition.copy(),
        "aryl alkyl thiourea formation": addition.copy(),
        "diaryl sulfide coupling": {
            "free amine": amine, "multiple thiols": "[SH].[SH]",
            "competing aryl iodide": "cI", "multiple aryl bromides": "cBr.cBr",
            "bromothiophenol": "cBr.[SH]", "alkylating agent": "[CX4][Br,I]",
        },
    }
