"""Conditional mono-N-arylation of primary alkylamines."""

_PRIMARY = "aryl bromide coupling with a primary alkylamine"
_IODIDE = "aryl iodide coupling with a primary alkylamine"
_STEPS = (_PRIMARY, _IODIDE)


def _families():
    # A six-carbon aromatic ring excludes azine displacement. Halogen and
    # hydrogen are shown as formal HX before scavenging by the base.
    site = "[c;+0;$(c1ccccc1):1]"
    for name, atom in zip(_STEPS, ("Br", "I")):
        yield (
            name,
            site + f"-[{atom};D1;+0:2].[NH2;D1;+0:3]-[CX4;+0:4]"
            ">>[c:1]-[NH:3]-[C:4].[*H:2]",
            site + f"-!@[NH;D2;+0:3]-[CX4;+0:4]>>[c:1]{atom}.[NH2:3]-[C:4]",
            "Pd catalyst, suitable phosphine ligand and base; limiting aryl halide and excess "
            "primary alkylamine. Check further N-arylation, dehalogenation and aryl "
            "chloride activation. For dihalides limit amine instead and check double "
            "coupling. HX is formal before base capture. No site ranking.",
            (atom + "c1ccccc1", "CCN"), ("CCNc1ccccc1", atom),
        )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]",
        "alkyl halide": "[CX4][Br,Cl,I]",
        "vinyl halide": "C=C[Cl,Br,I]", "another NH": "[NH,NH2,nH].[NH,NH2,nH]",
        "free NH and aryl halide on one feed": "c[Br,I].[NH,NH2,nH]",
        "thiol or sulfide": "[SX2]",
        "competing haloheteroarene": "[c;!$(c1ccccc1)][F,Cl,Br,I]",
        "cyano-activated aryl fluoride": "[$(Fc1ccccc1C#N),$(Fc1ccc(C#N)cc1)]",
        "activated acyl or sulfonyl group": "[$([C,S](=O)[F,Cl,Br,I]),$(C(=O)OC=O),$(C(=O)Oc)]",
        "other coupling handle": "[$(cB),$(cOS(=O)=O),$(C#[CH]),$(c[Sn])]",
        "epoxide or aziridine": "[O,N;r3]", "heterocumulene": "N=C=[O,S]",
        "hydroxyl": "[OH]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "conjugate acceptor": "C=C-C=O",
        "additional halides": "c[Br,I].c[Br,I].c[Br,I]",
    }
    return {name: {**common, "other aryl halide": "c" + other}
            for name, other in zip(_STEPS, ("I", "Br"))}
