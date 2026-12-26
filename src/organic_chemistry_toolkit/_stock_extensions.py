"""Net couplings that require both carbon-bearing partners in inventory."""

_DITHIANE = "dithiane formation with explicit 1,3-propanedithiol"
_OXAZOLINE = "oxazoline formation from an aromatic nitrile and amino alcohol"
_HYDROXYMETHYL = "alpha hydroxymethylation of a branched nitrile with formaldehyde"
_FURAN = "furan alpha formylation with DMF"
_STEPS = (_DITHIANE, _OXAZOLINE, _HYDROXYMETHYL, _FURAN)


def _families():
    chain = "[CH2;D2;+0:4]-[CH2;D2;+0:5]-[CH2;D2;+0:6]"
    yield (
        _DITHIANE,
        "[C;X3;+0;!$(C(=O)[!#6]):1]=[O;D1;+0:2].[SH;D1;+0:3]-" + chain +
        "-[SH;D1;+0:7]>>[C:1]1-[SH0:3]-[CH2:4]-[CH2:5]-[CH2:6]-[SH0:7]-1.[OH2:2]",
        "[C;X4;+0;!$(C([S])([S])[!#6;!S]):1]1-[S;D2;+0:3]-" + chain +
        "-[S;D2;+0:7]-1>>[C:1]=O.[SH:3]-[CH2:4]-[CH2:5]-[CH2:6]-[SH:7]",
        "Acid-catalyzed condensation with 1,3-propanedithiol; remove water. "
        "Allow for protonation of basic sites, then neutralize on workup.",
        ("CC=O", "SCCCS"), ("CC1SCCCS1", "O"),
    )
    # Retain the amino alcohol's C-N and C-O bonds. Restrict C4 to an
    # unsubstituted or gem-dialkyl carbon; no inversion at an alcohol.
    middle = "[CX4;+0;H2,$(C(-[CX4])(-[CX4])-[CX4]):4]-[CH2;D2;+0:5]"
    yield (
        _OXAZOLINE,
        "[C;D2;+0;$(C-c):1]#[N;D1;+0:2].[NH2;D1;+0:3]-" + middle +
        "-[OH;D1;+0:6]>>[C:1]1=[NH0:3]-[C:4]-[CH2:5]-[OH0:6]-1.[NH3:2]",
        "[C;D3;+0;$(C-c):1]1=[N;D2;+0:3]-" + middle +
        "-[O;D2;+0:6]-1>>[C:1]#N.[NH2:3]-[C:4]-[CH2:5]-[OH:6]",
        "Heat the nitrile and vicinal amino alcohol with ZnCl2. Net cyclization "
        "retains the nitrile carbon and releases its nitrogen as ammonia. "
        "Check ring stability and coordination by heteroatoms.",
        ("N#Cc1ccccc1", "CC(C)(N)CO"), ("CC1(C)COC(c2ccccc2)=N1", "N"),
    )
    # One acidic H only. Addition exhausts the alpha hydrogens, so a
    # subsequent alpha,beta elimination cannot give a Knoevenagel product.
    yield (
        _HYDROXYMETHYL,
        "[CH;D3;+0;$(C(-[#6])(-[#6])-[C]#N):1]-[C:2]#[N:3].[CH2;D1;+0:4]=[O;+0:5]"
        ">>[CH0:1](-[CH2:4]-[OH:5])-[C:2]#[N:3]",
        "[C;D4;+0;$(C(-[#6])(-[#6])(-[C]#N)-[CH2][OH]):1](-[CH2;D2:4]-[OH;D1:5])-[C:2]#[N:3]"
        ">>[CH:1]-[C:2]#[N:3].[CH2:4]=[OH0:5]",
        "Preform the alpha anion with LDA in dry THF at low temperature. "
        "Add anhydrous formaldehyde, then aqueous workup. No alpha configuration assumed.",
        ("CC(C)C#N", "C=O"), ("CC(C)(C#N)CO",),
    )
    furan = ";R1;+0;$(c1occc1):1]"
    yield (
        _FURAN,
        "[cH" + furan + ".[CH;D2;+0:2](=[0O;D1;+0:3])-[N;D3;+0;$(N([CH3])[CH3]):4]"
        ">>[cH0:1]-[CH:2]=[O:3].[NH:4]",
        "[cH0" + furan + "-[CH;D2;+0:2]=[O;D1;+0:3]>>[cH:1].[CH:2](=[O:3])N(C)C",
        "Activate DMF with POCl3 before adding the furan. Hydrolyze the iminium "
        "on workup. Alpha sites only. Dimethylamine is shown neutral. Oxygen "
        "balance is formal; the aldehyde oxygen comes from aqueous workup.",
        ("Cc1ccco1", "CN(C)C=O"), ("Cc1ccc(C=O)o1", "CNC"),
    )


def _restrictions():
    common = {"charged species": "[!+0]", "alkyl halide or epoxide": "[$([CX4][Cl,Br,I]),$([O;r3])]",
              "peroxide": "OO"}
    protic = {"protic competitor": "[OH,NH,NH2,nH,SH]"}
    return {
        _DITHIANE: {**common, "multiple carbonyls": "C=O.C=O", "additional nucleophile": "[OH,NH,NH2,nH]",
                    "thiol on carbonyl partner": "[SH].C=O", "acetal": "[CX4]([O;D2])[O;D2]",
                    "conjugated acceptor": "C=,#[C]-C=O", "terminal alkyne": "[CH]#C"},
        _OXAZOLINE: {**common, "carbonyl": "C=O", "multiple nitriles": "C#N.C#N",
                     "other protic site": "[SH,NH,nH]", "extra hydroxyl": "[OH].[OH]",
                     "extra amine": "[NH2].[NH2]", "protic nitrile": "C#N.[OH,NH2]",
                     "tertiary amine": "[NX3;H0]", "activated aryl halide": "n:c-[F,Cl]"},
        _HYDROXYMETHYL: {**common, **protic, "extra nitrile": "C#N.C#N",
                         "additional carbonyl": "[C;!H2]=O", "terminal alkyne": "[CH]#C",
                         "other heteroatom": "[$([N;!$(N#C)]),n,S,P]", "metal exchange": "[Br,I]"},
        _FURAN: {**common, **protic, "other ring heteroatom": "[n,s]", "second furan": "o.o",
                 "other amine": "[N;!$(NC=O)]", "other reactive carbonyl": "[C;!$(C(=O)O);!$(C(=O)N)]=O",
                 "amide on substrate": "o.NC=O", "unsaturated side chain": "C=,#C"},
    }
