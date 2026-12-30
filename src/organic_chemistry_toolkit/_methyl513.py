"""Single alkyl transfer to competing aromatic O, N and S sites."""
from ._primary_transfer import _GROUPS

_METHYL = "limiting dimethyl sulfate methylation of a diphenol or aminophenol"
_SITES = tuple(f"aminothiophenol substitution with a primary {label}" for label, *_ in _GROUPS[3:])
_STEPS = (_METHYL, *_SITES)


def _families():
    other = "[OH,NH2;D1;+0;$(*-c1ccccc1):9]"
    feed = "([OH,NH2;D1;+0;$(*-c1ccccc1):1]." + other + ")"
    ether = "([OH0,NH;D2;+0;$(*-c1ccccc1):1]-[CH3:2]." + other + ")"
    yield (
        _METHYL,
        feed + ".[CH3:2]-[O:3]-[S:4](=[O:5])(=[O:6])-[O:7]-[CH3:8]"
        ">>([*:1]-[CH3:2].[*:9]).[OH:3]-[S:4](=[O:5])(=[O:6])-[O:7]-[CH3:8]",
        ether + ">>([*:1].[*:9]).[CH3:2]OS(=O)(=O)OC",
        "Use limiting dimethyl sulfate with excess substrate and mild base. "
        "Compare distinct phenoxide and aniline sites, hydrolysis and repeated "
        "alkylation. Methyl hydrogen sulfate is formal. No site preference.",
        ("Oc1ccc(O)cc1", "COS(=O)(=O)OC"), ("COc1ccc(O)cc1", "COS(=O)(=O)O"),
    )
    # Both donor sites are on the same substrate. A primary carbon is
    # required; exclude neopentyl and heteroatom-substituted methylenes.
    spectator = "[SH,NH2;D1;+0;$(*-c1ccccc1):9]"
    donor = "([SH,NH2;D1;+0;$(*-c1ccccc1):1]." + spectator + ")"
    carbon = "[CH2;D2;+0;$(C-[#6]);!$(C-[CX4;H0]):2]"
    bound = "([SH0,NH;D2;+0;$(*-c1ccccc1):1]-!@" + carbon + "." + spectator + ")"
    for name, (_, tail, leaving) in zip(_SITES, _GROUPS[3:]):
        yield (
            name, donor + "." + carbon + f"-[{leaving};D2;+0:3]"
            ">>([*:1]-[CH2:2].[*:9]).[OH:3]",
            bound + ">>([*:1].[*:9]).[CH2:2]" + tail,
            "Use mild base and limiting primary sulfonate. Compare S and N attack, "
            "elimination, disulfide formation and repeated alkylation. The sulfonic "
            "acid denotes the protonated leaving group. No site preference assigned.",
            ("Nc1ccccc1S", "CC" + tail), ("CCSc1ccccc1N", tail),
        )


def _restrictions():
    common = {
        "charged site": "[!+0]", "explicit hydrogen": "[#1]",
        "diamine": "[NH2].[NH2]",
        "reactive halide": "[$([CX4][Cl,Br,I]),$(C(=O)[F,Cl,Br,I])]",
        "epoxide": "[O;r3]", "activated alkene": "C=C-C=O",
    }
    return {
        _METHYL: {**common, "other nitrogen": "[#7;!$([NH2]-c)]",
                  "third site": "[NH2,OH].[NH2,OH].[NH2,OH]",
                  "nonphenolic OH": "[OH;!$(Oc)]", "sulfur on arene": "c.[#16]"},
        **{name: {**common, "other nitrogen": "[#7;!$([NH2]-c);!$(N#C)]",
                  "multiple thiols": "[SH].[SH]", "alcohol or acid": "[OH]",
                  "reactive carbonyl": "C=O", "multiple sulfonates": "OS(=O)=O.OS(=O)=O",
                  "nucleophile on sulfonate": "[SH,NH2].OS(=O)=O"}
           for name in _SITES},
    }
