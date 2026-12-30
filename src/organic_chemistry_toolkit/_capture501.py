"""Conditional nitrile capture and heteroarene formylation; net edits only."""

_IMIDAZOLINE = "nitrile condensation with ethylenediamine to an imidazoline"
_PYRAZOLE = "aminopyrazole formation from a beta-ketonitrile and hydrazine"
_PEROXIDE = "alkaline peroxide hydration of a nitrile"
_DMF = "pyrrole or indole formylation with DMF"
_RIECHE = "aryl ether formylation with dichloromethyl methyl ether"
_OXINDOLE = "oxindole C3 condensation with an aromatic aldehyde"
_STEPS = (_IMIDAZOLINE, _PYRAZOLE, _PEROXIDE, _DMF, _RIECHE, _OXINDOLE)
_REDUCTIONS = ("borane nitrile reduction", "nitrile catalytic hydrogenation")


def _reduction_blocks():
    # These two routes do not share LiAlH4's ester reduction profile.
    # Neither gets a blanket exemption for other reducible functions.
    common = {
        "other nitrile": "C#N.C#N", "multiple bond": "[$(C=C),$(C#C),$(C=N)]",
        "aldehyde or ketone": "[$([#6][CH]=O),$([#6]C(=O)[#6])]",
        "activated acyl group": "[$(C(=O)[Cl,Br,I,F]),$(C(=O)OC=O)]",
        "epoxide": "[O;r3]", "nitro": "[N+](=O)[O-]", "peroxide": "OO",
        "alkyl halide": "[CX4][Br,Cl,I]", "sulfonyl halide": "S(=O)(=O)[Cl,Br]",
    }
    return {
        _REDUCTIONS[0]: {**common, "acid or amide": "C(=O)[OH,N]", "free hydroxyl": "[OH]"},
        _REDUCTIONS[1]: {**common, "sulfur": "[S,s]", "aryl halide": "c[Cl,Br,I]",
                         "benzyl cleavage": "c[CH2][O,N]", "heteroaromatic": "[n,o]"},
    }


def _families():
    # The ring fixes C3. The exocyclic alkene has no assigned E/Z geometry.
    rim = "1-[C:5](=[O:6])-[NH:7]-[c:8]:[c:9]-1"
    yield (
        _OXINDOLE,
        "[c:1]-[CH;D2:2]=[O:3].[CH2:4]" + rim
        + ">>[c:1]-[CH:2]=[CH0:4]" + rim + ".[OH2:3]",
        "[c:1]-[CH;D2:2]=!@[CH0:4]" + rim + ">>[c:1]-[CH:2]=O.[CH2:4]" + rim,
        "Condense the aromatic aldehyde with oxindole under mild amine catalysis. "
        "Net C3 addition and dehydration. Check E/Z mixtures and further conjugate "
        "addition. No geometry or product ratio assigned.",
        ("O=Cc1ccccc1", "O=C1Cc2ccccc2N1"), ("O=C1Nc2ccccc2C1=Cc1ccccc1", "O"),
    )
    nitrile = "[C;D2;+0;$(C-[#6]):1]#[N;D1;+0:2]"
    yield (
        _IMIDAZOLINE,
        nitrile + ".[NH2;D1;+0:3]-[CH2;D2:4]-[CH2;D2:5]-[NH2;D1;+0:6]"
        ">>[C:1]1=[NH0:3]-[CH2:4]-[CH2:5]-[NH:6]-1.[NH3:2]",
        "[C;D3;+0;$(C-[#6]):1]1=[N;D2;+0:3]-[CH2;D2:4]-[CH2;D2:5]-[NH;D2;+0:6]-1"
        ">>[C:1]#N.[NH2:3]-[CH2:4]-[CH2:5]-[NH2:6]",
        "Heat with excess free ethylenediamine under nitrile cyclocondensation "
        "conditions, then isolate the free base. Both ring nitrogens come from "
        "the diamine; nitrile nitrogen leaves as ammonia. Check incomplete "
        "cyclization and competing substitution. No tautomer preference.",
        ("CCC#N", "NCCN"), ("CCC1=NCCN1", "N"),
    )
    yield (
        _PYRAZOLE,
        "[#6:1]-[C;R0:2](=[O:3])-[CH2;R0:4]-[C:5]#[N:6]."
        "[NH2;D1;+0:7]-[NH2;D1;+0:8]"
        ">>[*:1]-[c:2]1:[cH:4]:[c:5](-[NH2:6]):[nH:8]:[nH0:7]:1.[OH2:3]",
        "[#6:1]-[c;R1:2]1:[cH;R1:4]:[c;R1:5](-[NH2;D1:6]):[nH;R1:8]:[nH0;D2:7]:1"
        ">>[*:1]-[C:2](=O)-[CH2:4]-[C:5]#[NH0:6].[NH2:7]-[NH2:8]",
        "Warm the beta-ketonitrile with hydrazine in alcohol. Net hydrazone "
        "formation and cyclization; ketone oxygen leaves in water and nitrile "
        "nitrogen becomes the amino group. One NH tautomer shown, not ranked.",
        ("CC(=O)CC#N", "NN"), ("Cc1cc(N)[nH]n1", "O"),
    )
    # Do not invent an atomic oxygen coproduct for a one-nitrile template.
    # Reject labelled peroxide: the net template cannot locate both O atoms.
    yield (
        _PEROXIDE,
        nitrile + ".[0OH;D1;+0:3]-[0OH;D1;+0]>>[C:1](=[OH0:3])-[NH2:2]",
        "[C;D3;+0;$(C-[#6]):1](=[0O;D1:3])-[NH2;D1;+0:2]>>[C:1]#[NH0:2].[OH:3]O",
        "Aqueous H2O2 under mild alkaline conditions, then neutralize. Net "
        "hydration to the primary amide. Peroxide consumption and oxygen evolution "
        "are not balanced here. Check competing oxidation and further hydrolysis.",
        ("N#Cc1ccccc1", "OO"), ("NC(=O)c1ccccc1",),
    )
    # Both alpha and beta C-H sites are candidates. Do not extend six-ring
    # directing votes to this competition. Only C-H substitution is represented.
    ring = ";$(c1:n:c:c:c:1),$(c1:c:n:c:c:1);+0:1]"
    yield (
        _DMF,
        "[cH" + ring + ".[CH;D2;+0:2](=[0O;D1])-[N;D3;+0:3]([CH3:4])[CH3:5]"
        ">>[cH0:1]-[CH:2]=O.[NH:3]([CH3:4])[CH3:5]",
        "[cH0" + ring + "-[CH;D2:2]=[0O;D1]>>[cH:1].[CH:2](=O)N(C)C",
        "Activate DMF with POCl3 before adding the heteroarene, then hydrolyze "
        "and neutralize. DMF supplies the aldehyde carbon; workup supplies its "
        "oxygen. Phosphorus residues omitted. Compare open pyrrolic sites and "
        "N attack; strong N withdrawal can suppress reaction. No site ranking.",
        ("c1ccc2[nH]ccc2c1", "CN(C)C=O"), ("O=Cc1c[nH]c2ccccc12", "CNC"),
    )
    directed = ";$(c1ccccc1-O-[CX4,c]),$(c1ccc(-O-[CX4,c])cc1);+0:1]"
    yield (
        _RIECHE,
        "[cH" + directed + ".[CH;D3;+0:2]([Cl:3])([Cl:4])-[0O;D2:5]-[CH3:6]"
        ">>[cH0:1]-[CH:2]=O.[OH:5]-[CH3:6].[ClH:3].[ClH:4]",
        "[cH0" + directed + "-[CH;D2:2]=[0O;D1]>>[cH:1].[CH:2](Cl)(Cl)OC",
        "Rieche formylation: activate dichloromethyl methyl ether with a Lewis acid "
        "then hydrolyze. Compare ortho and para capture, ether cleavage and "
        "coordination. Water is implicit. Methanol and two HCl are formal "
        "workup products; no oxygen isotope assignment.",
        ("COc1ccccc1", "COC(Cl)Cl"), ("COc1ccc(C=O)cc1", "CO", "Cl", "Cl"),
    )


def _restrictions():
    common = {
        "charged partner": "[!+0]", "explicit hydrogen": "[#1]",
        "epoxide or aziridine": "[O,N;r3]", "activated acyl or sulfonyl group":
        "[$([C,S](=O)[F,Cl,Br,I]),$(C(=O)OC=O)]", "thiol": "[SH]",
        "aldehyde": "[#6][CH]=O", "Michael acceptor": "C=C-C(=O)",
    }
    capture = {**common, "second nitrile": "C#N.C#N", "alkyl halide": "[CX4][Br,Cl,I]",
               "ester": "[#6]C(=O)O[#6]", "acid": "C(=O)[OH]", "conjugated nitrile": "C=CC#N",
               "competing activated halide": "[$(n:c-[F,Cl,Br,I]),$(n:c:c:c-[F,Cl,Br,I])]",
               "acyl cyanide": "C(=O)C#N", "additional amine": "[NH,NH2].C#N"}
    formyl = {**common, "other carbonyl": "[#6]C(=O)[#6]", "alcohol or phenol": "[OH]",
              "free amine": "[NH,NH2]", "alkene": "C=C", "alkyne": "C#C",
              "acetal": "[CX4](O)O", "additional formamide": "NC=O.NC=O"}
    return {
        _OXINDOLE: {**common, "aldehyde": "[CH]=O.[CH]=O", "ketone": "[#6]C(=O)[#6]",
                    "free amine": "[NH,NH2;!$(NC=O)]", "alkyl halide": "[CX4][Cl,Br,I]",
                    "other oxindole": "O=C1Cc2ccccc2N1.O=C1Cc2ccccc2N1"},
        _IMIDAZOLINE: {**capture, "carbonyl competitor": "C=O", "sulfonate": "COS(=O)=O"},
        _PYRAZOLE: {**capture, "additional carbonyl": "C=O.C=O", "additional hydrazine": "NN.NN"},
        _PEROXIDE: {**common, "second nitrile": "C#N.C#N", "oxidizable sulfur": "[SX2,SX3]",
                    "alkene": "C=C", "alkyne": "C#C", "alkyl halide": "[CX4][Cl,Br,I]",
                    "free alkylamine": "[N;!$(NC=O)]-[CX4]", "ketone": "[#6]C(=O)[#6]",
                    "ester": "[#6]C(=O)O[#6]", "acyl cyanide": "C(=O)C#N"},
        _DMF: {**formyl, "alkyl halide": "[CX4][Cl,Br,I]", "primary amide": "C(=O)[NH2]"},
        _RIECHE: {**formyl, "basic nitrogen": "[n,N]", "alkyl bromide or iodide": "[CX4][Br,I]"},
    }
