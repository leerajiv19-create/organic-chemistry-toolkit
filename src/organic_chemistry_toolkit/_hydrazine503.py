"""Conditional nitrile capture and cyclodehydration of N'-azinyl hydrazides."""

_ADDITION = "amidrazone formation from a nitrile and hydrazine"
_IMINO = "hydrazine addition to a nitrile (imino tautomer)"
_CLOSURE = "fused 1,2,4-triazole from a vicinal acylhydrazinoazine"
_STEPS = (_ADDITION, _IMINO, _CLOSURE)


def _families():
    # 2 is the nitrile N, 3 is the attacking hydrazine end. Both
    # orientations matter for singly labelled hydrazine.
    carbon = "[C;D3;+0;$(C-[#6]):1]"
    for name, product, site, example in (
        (_ADDITION, "[C:1](-[NH2:2])=[NH0:3]-[NH2:4]",
         carbon + "(-[NH2;D1;+0:2])=[NH0;D2;+0:3]-[NH2;D1;+0:4]", "CC(N)=NN"),
        (_IMINO, "[C:1](=[NH:2])-[NH:3]-[NH2:4]",
         carbon + "(=[NH;D1;+0:2])-[NH;D2;+0:3]-[NH2;D1;+0:4]", "CC(=N)NN"),
    ):
        yield (
            name,
            "[C;D2;+0;$(C-[#6]):1]#[N;D1;+0:2].[NH2;D1;+0:3]-[NH2;D1;+0:4]>>"
            + product,
            site + ">>[C:1]#[NH0:2].[NH2:3]-[NH2:4]",
            "Warm free hydrazine with a reactive nitrile in alcohol. N attack "
            "and proton transfer give RC(=NH)NHNH2, tautomeric with RC(NH2)=NNH2. "
            "Separate drawings, no tautomer or E/Z preference. Model one addition; "
            "compare other nitrile sites, further capture and annulation. "
            "Unactivated nitriles may require activation or fail to react. With "
            "N-Boc protection assume mild exposure and verify carbamate survival; "
            "avoid forcing conditions and acidic workup.",
            ("CC#N", "NN"), (example,),
        )

    # Trace the complete azine perimeter, excluding azoles and biaryl edges.
    # R1 on the reacting pair leaves room for benzo fusion elsewhere.
    tail = "".join(f":[c,n;+0:{i}]" for i in range(7, 11)) + ":1"
    kept = "".join(f":[*:{i}]" for i in range(7, 11)) + ":1"
    acyl = "[C;X3;+0;H1,$(C-[#6]):5]"
    yield (
        _CLOSURE,
        "[n;D2;R1;+0:1]1:[c;R1;+0:2](-[NH;D2;+0:3]-[NH;D2;+0:4]-"
        + acyl + "=[O;D1;+0:6])" + tail +
        ">>[nH0:1]12:[c:2](:[nH0:3]:[nH0:4]:[c:5]:2)" + kept + ".[OH2:6]",
        "[n;D3;R2;+0:1]12:[c;R2;+0:2](:[n;D2;R1;+0:3]:[n;D2;R1;+0:4]:"
        "[c;R1;+0;H1,$(c-[#6]):5]:2)" + tail +
        ">>[n:1]1:[c:2](-[NH:3]-[NH:4]-[C:5]=O)" + kept,
        "Heat the terminally acylated hydrazinoazine under dehydrating conditions. "
        "Adjacent azine N attacks activated acyl C; net aromatization removes "
        "carbonyl O and both NH hydrogens as formal water. Compare alternative "
        "adjacent N sites, incomplete closure and Dimroth rearrangement. "
        "Electron-poor ring N may be insufficiently nucleophilic.",
        ("CC(=O)NNc1ccccn1",), ("Cc1nnc2ccccn12", "O"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "alkyl halide": "[CX4][Cl,Br,I]", "epoxide or aziridine": "[O,N;r3]",
        "activated haloarene": "[$(n:c-[F,Cl,Br,I]),$(n:c:c:c-[F,Cl,Br,I]),"
        "$(N#C-c:c-[F,Cl,Br,I]),$(N#C-c:c:c:c-[F,Cl,Br,I])]",
        "other electrophile": "[$(C=S),$(C=N),$(S(=O)[F,Cl,Br,I])]",
    }
    addition = {
        **common, "carbonyl": "[C;!$(C(-[N;X3](-[#6])-[#6])(=O)OC([CH3])([CH3])[CH3])]=O",
        "multiple carbonyls": "C=O.C=O", "conjugated alkene": "C=C-C#N",
        "hydrazino nitrile": "NN.C#N",
    }
    closure = {
        **common, "additional carbonyl": "C=O.C=O", "nitrile": "C#N",
        "additional nucleophile": "[OH,SH,NH2,nH]", "extra NH": "[NH].[NH].[NH]",
    }
    return {_ADDITION: addition, _IMINO: addition.copy(), _CLOSURE: closure}
