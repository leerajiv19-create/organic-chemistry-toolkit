"""Cu-promoted aryl iodide coupling; retain competing aniline capture."""

_THIOL = "aryl iodide coupling with a thiophenol"
_MIXED = "aryl iodide coupling at sulfur or nitrogen of an aminothiophenol"
_STEPS = (_THIOL, _MIXED)


def _families():
    ipso = "[c;$(c1ccccc1):3]"
    electrophile = ipso + "-[I;D1;+0:4]"
    conditions = (
        "CuI with a supporting ligand and mild base under inert atmosphere. "
        "Use limiting aryl iodide. HI represents the acid captured by base. "
        "Check disulfide formation, copper binding and dehalogenation. "
        "This coupling does not require activation for direct aromatic substitution."
    )
    yield (
        _THIOL,
        electrophile + ".[SH;D1;+0:1]-[c;$(c1ccccc1):2]>>[c:3]-[SH0:1]-[c:2].[IH:4]",
        ipso + "-!@[S;D2;X2;+0:1]-[c;$(c1ccccc1):2]>>[c:3]I.[SH:1]-[c:2]",
        conditions, ("Ic1ccccc1", "Cc1ccc(S)cc1"), ("Cc1ccc(Sc2ccccc2)cc1", "I"),
    )
    # Require both sites on one partner. Either can be atom 1. Its H
    # count must be recomputed in both directions for bracketed isotopes.
    free = "[$([SH]-c1ccccc1),$([NH2]-c1ccccc1);D1;+0"
    bound = "[$([SH0]-c1ccccc1),$([NH]-c1ccccc1);D2;+0:1]"
    yield (
        _MIXED,
        electrophile + f".({free}:1].{free}:2])>>([c:3]-[*:1].[*:2]).[IH:4]",
        f"({ipso}-!@{bound}.{free}:2])>>[c:3]I.([*:1].[*:2])",
        conditions + " Compare C–S and C–N formation and check further arylation. "
        "No preference between the two sites is assigned.",
        ("Ic1ccccc1", "Nc1ccc(S)cc1"), ("Nc1ccc(Sc2ccccc2)cc1", "I"),
    )


def _restrictions():
    common = {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "multiple thiols": "[SH].[SH]", "multiple iodides": "I.I",
        "iodinated nucleophile": "[SH].I", "other leaving group": "[Br,$([CX4]Cl)]",
        "disulfide or peroxide": "[$(SS),$(OO)]",
        "acid, alcohol or phenol": "[OH]", "aromatic NH": "[nH]",
        "activated acyl or sulfonyl group": "[C,S](=O)[Cl,F]",
        "epoxide or aziridine": "[O,N;r3]", "alkyl sulfonate": "[CX4]OS(=O)=O",
        "Michael acceptor": "C=C-[$(C=O),$(C#N),$(S(=O)=O)]",
        "aldehyde": "[CH]=O",
    }
    return {
        _THIOL: {**common, "free NH": "[NH,NH2]"},
        _MIXED: {**common, "two primary amines": "[NH2].[NH2]",
                 "other NH": "[NH]", "amino electrophile": "[NH2].I"},
    }
