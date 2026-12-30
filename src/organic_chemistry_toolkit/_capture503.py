"""Net heterocycle construction, thiophene formylation and carbamate capture."""

_OXAZOLES = tuple(f"oxazole formation from an alpha-{x} ketone and primary amide"
                  for x in ("chloro", "bromo"))
_THIOPHENE = "thiophene formylation with DMF"
_CARBAMATE = "alcohol addition to an isocyanate to form a carbamate"
_STEPS = (*_OXAZOLES, _THIOPHENE, _CARBAMATE)


def _families():
    for name, x in zip(_OXAZOLES, ("Cl", "Br")):
        yield (
            name,
            f"[{x};D1;+0:6]-[CH2;D2;+0:5]-[C;D3;+0;$(C(-[#6])-[#6]):4](=[O;D1;+0:7])"
            ".[O;D1;+0:1]=[C;D3;+0;$(C-[#6]):2]-[NH2;D1;+0:3]"
            ">>[o:1]1:[c:2]:[nH0:3]:[c:4]:[cH:5]:1.[OH2:7].[*H:6]",
            "[o;R1:1]1:[c;R1;$(c-[#6]):2]:[nH0;D2;+0:3]:[c;R1;$(c-[#6]):4]:[cH;R1:5]:1"
            f">>{x}-[CH2:5]-[C:4]=O.[O:1]=[C:2]-[NH2:3]",
            "Heat the alpha-halo ketone with the primary amide under oxazole-forming "
            "conditions. This net candidate assumes amide O-alkylation followed by "
            "cyclodehydration. Amide oxygen becomes ring oxygen; ketone oxygen is "
            "drawn in water. HX is formal. Check competing N-alkylation, incomplete "
            "closure, acid sensitivity and oxygen exchange. No regioisomer ratio.",
            ("CC(=O)C" + x, "CCC(N)=O"), ("CCc1nc(C)co1", "O", x),
        )
    site = ";+0;$(c1sccc1),$(c1cscc1):1]"
    yield (
        _THIOPHENE,
        "[cH" + site + ".[CH;D2;+0:2](=[0O;D1])-[N;D3;+0:3]([CH3:4])[CH3:5]"
        ">>[cH0:1]-[CH:2]=O.[NH:3]([CH3:4])[CH3:5]",
        "[cH0" + site + "-[CH;D2:2]=[0O;D1]>>[cH:1].[CH:2](=O)N(C)C",
        "Activate DMF with POCl3 before adding the thiophene, then hydrolyze and "
        "neutralize. The aldehyde carbon comes from DMF, oxygen from workup. "
        "Phosphorus residues omitted. Compare alpha and beta positions; electron "
        "withdrawal or competing coordination can inhibit substitution.",
        ("c1ccsc1", "CN(C)C=O"), ("O=Cc1cccs1", "CNC"),
    )
    yield (
        _CARBAMATE,
        "[N;D2;+0;$(N-[CX4,c]):1]=[C;D2;+0:2]=[O;D1;+0:3]."
        "[OH;D1;+0;$(O-[CX4;H1,H2,H3]):4]>>[NH:1]-[C:2](=[O:3])-[OH0:4]",
        "[NH;D2;+0;$(N-[CX4,c]):1]-!@[C;D3;+0:2](=[O;D1;+0:3])-!@"
        "[O;D2;+0;$(O-[CX4;H1,H2,H3]):4]>>[NH0:1]=[C:2]=[O:3].[OH:4]",
        "Dry primary or secondary alcohol and a monoisocyanate; allow proton "
        "transfer after oxygen attack. The original alcohol C-O bond remains "
        "intact. Check competing hydrolysis, urea formation and oligomerization.",
        ("O=C=Nc1ccccc1", "CCO"), ("CCOC(=O)Nc1ccccc1",),
    )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "epoxide": "[O;r3]",
        "peroxide": "OO", "thiol": "[SH]", "activated acyl group": "[C,S](=O)[Cl,Br,F,I]",
        "other aldehyde": "[#6][CH]=O", "anhydride": "C(=O)OC=O",
    }
    oxazole = {
        **common, "extra alkyl halide": "[CX4][Br,Cl,I].[CX4][Br,Cl,I]",
        "haloamide": "[CX4][Br,Cl,I].C(=O)[NH2]",
        "other carbonyl": "[C;!$(C(=O)N)](=O).[C;!$(C(=O)N)](=O)",
        "multiple amides": "[NH2].[NH2]", "other NH": "[NH,nH]",
        "other donor": "[OH,SX2,$([N;!$(NC=O)])]",
        "acid-sensitive group": "[$(OC([CH3])([CH3])[CH3]),$(O[Si]),$(O[CX4]O)]",
        "Michael acceptor": "C=C-C=O",
    }
    return {
        **dict.fromkeys(_OXAZOLES, oxazole),
        _THIOPHENE: {**common, "free NH or OH": "[OH,NH,NH2,nH]", "alkene": "C=C",
                     "alkyne": "C#C", "other activated ring": "[o,$(n1cccc1)]",
                     "other carbonyl": "[#6]C(=O)[#6,N,O]", "alkyl halide": "[CX4][Cl,Br,I]"},
        _CARBAMATE: {**common, "free NH": "[NH,NH2,nH]", "multiple alcohols": "[OH].[OH]",
                     "other isocyanate": "N=C=O.N=C=O", "hydroxy isocyanate": "[OH].N=C=O",
                     "alkyl halide": "[CX4][Cl,Br,I]", "acid": "C(=O)[OH]"},
    }
