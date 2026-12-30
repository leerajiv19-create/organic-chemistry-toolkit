"""DMF dimethyl acetal condensations and net heterocycle closures."""

_DMA = "activated ketone methylene condensation with DMF-DMA"
_GUAN = "enaminone cyclization with an N,N-disubstituted guanidine"
_PYRIDONE = "2-pyridone formation from a diaryl enaminone and cyanoacetamide"
_BROMINE = "alkylbenzene ring bromination with molecular bromine"
_STEPS = (_DMA, _GUAN, _PYRIDONE, _BROMINE)
_DONOR = "COC(OC)N(C)C"


def _families():
    # A benzyl ketone or a 1,3-dicarbonyl. A second ketone can match
    # either way; the two mappings describe the same methylene edit.
    keto = "[C;X3;+0;$(C(-[#6])-[#6]):1](=[O;D1;+0:4])-"
    active = ";$(C-c),$(C(-C(=O)[#6])-C(=O)[#6]),$(C-C(=O)O[CX4])"
    amino = "[N;D3;+0:5]([CH3:6])[CH3:7]"
    tail = "=[CH;D2;+0:3]-" + amino
    yield (
        _DMA,
        keto + "[CH2;R0;+0" + active + ":2].[CH;D3;+0:3]([O:8][CH3:9])([O:10][CH3:11])-" + amino
        + ">>[C:1](=[O:4])-[CH0:2]=[CH:3]-[N:5]([C:6])[C:7].[OH:8][C:9].[OH:10][C:11]",
        keto + "[C;R0;D3;+0" + active + ":2]" + tail
        + ">>[C:1](=[O:4])-[CH2:2].[CH:3](OC)(OC)-" + amino,
        "DMF dimethyl acetal under dry conditions, not DMF. The methylene "
        "loses two H; the acetal CH and dimethylamino group stay together. "
        "Two methanols leave. Compare E/Z and competing enolization; no geometry assigned.",
        ("CCOC(=O)CC(C)=O", _DONOR), ("CCOC(=O)C(=CN(C)C)C(C)=O", "CO", "CO"),
    )
    # C5 retains the ester. The dialkylated guanidine nitrogen stays
    # exocyclic; the other two nitrogen atoms become the ring nitrogens.
    dialkyl = "[N;D3;+0;$(N(-[CX4])-[CX4]):11]"
    ester = "[$(C-C(=O)O[CX4]);R0;D3;+0:2]"
    yield (
        _GUAN,
        keto + ester + tail + ".[NH2:8][C:9](=[NH:10])" + dialkyl
        + ">>[c:1]1:[c:2]:[cH:3]:[n:8]:[c:9](-[N:11]):[n:10]:1.[OH2:4].[NH:5]([C:6])[C:7]",
        "[c;$(c-[#6]):1]1:[c;$(c-C(=O)O[CX4]):2]:[cH:3]:[n:8]:[c:9](-" + dialkyl + "):[n:10]:1"
        ">>[C:1](=O)-[C:2]=[CH:3]N(C)C.[NH2:8][C:9](=[NH:10])[N:11]",
        "Free N,N-disubstituted guanidine, warm then neutralize. Net "
        "pyrimidine closure at the ketone; check competing ester attack, "
        "hydrolysis and alternative ring closure. Dimethylamine and water leave.",
        ("CCOC(=O)C(=CN(C)C)C(C)=O", "N=C(N)N(C)C"),
        ("CCOC(=O)c1cnc(N(C)C)nc1C", "CNC", "O"),
    )
    yield (
        _PYRIDONE,
        "[C;$(C-c):1](=[O:4])-[C;R0;$(C-c):2]" + tail
        + ".[NH2:8][C:9](=[O:10])[CH2:11][C:12]#[N:13]"
        ">>[c:1]1:[c:2]:[cH:3]:[c:11](-[C:12]#[N:13]):[c:9](=[O:10]):[nH:8]:1"
        ".[OH2:4].[NH:5]([C:6])[C:7]",
        "[c;$(c-c):1]1:[c;$(c-c):2]:[cH:3]:[c:11](-[C:12]#[N:13]):[c:9](=[O:10]):[nH:8]:1"
        ">>[C:1](=O)-[C:2]=[CH:3]N(C)C.[NH2:8][C:9](=[O:10])[CH2:11][C:12]#[N:13]",
        "Base-promoted condensation with cyanoacetamide then neutral workup. "
        "The amide supplies the lactam carbonyl and ring nitrogen. Compare "
        "other addition sites and tautomerism; show the 2-pyridone form.",
        ("CN(C)C=C(c1ccccc1)C(=O)c1ccccc1", "NC(=O)CC#N"),
        ("N#Cc1cc(-c2ccccc2)c(-c2ccccc2)[nH]c1=O", "CNC", "O"),
    )
    # A saturated alkyl substituent on the same benzene ring. Include
    # all available positions, including on a saturated fused system.
    ring = ";$(c1c([CX4])cccc1),$(c1cc([CX4])ccc1),$(c1ccc([CX4])cc1):1]"
    yield (
        _BROMINE,
        "[cH" + ring + ".[Br;D1:2][Br;D1:3]>>[cH0:1][Br:2].[BrH:3]",
        "[cH0" + ring + "-[Br:2]>>[cH:1].[Br:2]Br",
        "Br2 with Lewis acid under electrophilic conditions, without radical initiation. "
        "Compare ring positions, benzylic bromination and further substitution. "
        "Check amide coordination to Lewis acid. No site preference assigned.",
        ("Cc1ccccc1", "BrBr"), ("Cc1ccc(Br)cc1", "Br"),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "isotopic hydrogen": "[#1;!0*]", "protic competitor": "[OH,SH,nH]",
        "alkyl halide": "[CX4][Cl,Br,I]", "activated donor": "[C,S](=O)[F,Cl,Br,I]",
        "aldehyde": "[CH]=O", "epoxide or peroxide": "[$([O;r3]),$(OO)]",
        "third carbonyl": "C=O.C=O.C=O",
    }
    return {
        _BROMINE: {**common, "heteroarene": "[n,o,s]", "non-amide N": "[N;!$(N(C=O)([CX4])[CX4])]",
                   "other carbonyl": "[C;!$(C(=O)N)]=O", "ether": "[OX2]",
                   "competing unsaturation": "C=,#C", "sulfur": "S", "aryl halide": "c[Cl,Br,I]"},
        _DMA: {**common, "free amine": "[NH,NH2]", "cyano methylene": "[CH2]C#N"},
        _GUAN: {**common, "NH on ketone": "[NH,NH2].C=O", "second guanidine": "N=C(N)N.N=C(N)N"},
        _PYRIDONE: {**common, "NH on ketone": "[NH,NH2].C=C", "second nitrile": "C#N.C#N"},
    }
