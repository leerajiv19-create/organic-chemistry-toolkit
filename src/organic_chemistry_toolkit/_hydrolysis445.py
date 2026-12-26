"""Net acyl–oxygen cleavage with a separate, atom-traced oxygen donor."""

_DONORS = (
    ("hydroxide then acid workup", "[OH-]", "[OH;D0;-1:5]", "[OH-:5]",
     "Aqueous hydroxide, then separate acid workup. The carboxylate requires "
     "one additional proton from workup for the neutral endpoint."),
    ("water", "O", "[OH2;D0;+0:5]", "[OH2+0:5]",
     "Excess water with catalytic acid and heat. Reversible; compare esterification."),
)
_ALKYL = (
    ("methyl", "C", "[CH3;D1;+0:4]"),
    ("ethyl", "CC", "[CH2;D2;+0:4]-[CH3;D1;+0:6]"),
)
_STEPS = tuple(f"{group} ester hydrolysis with {medium}"
               for medium, *_ in _DONORS for group, *_ in _ALKYL)


def _families():
    acyl = "[C;X3;+0;$(C-[#6]):1](=[O;D1;+0:2])-!@"
    for medium, donor, query, restored, conditions in _DONORS:
        for group, alkyl, arm in _ALKYL:
            yield (
                f"{group} ester hydrolysis with {medium}",
                acyl + "[O;D2;+0:3]-" + arm + "." + query +
                ">>[C:1](=[O:2])-[OH+0:5].[OH:3]-[C:4]" + ("-[C:6]" if alkyl == "CC" else ""),
                acyl + "[OH;D1;+0:5]>>[C:1](=[O:2])-O" + alkyl + "." + restored,
                conditions + " Net acyl substitution retains the alkoxy oxygen in the "
                "alcohol. Incoming oxygen drawn as acid OH is one bookkeeping path; "
                "oxygen exchange and alternative protonation sites are not resolved.",
                ("CCC(=O)O" + alkyl, donor), ("CCC(=O)O", alkyl + "O"),
            )


def _restrictions():
    return {name: {
        "mixed donor inventory": "[O;D0].[*]",
        "additional ester or anhydride": "C(=O)[OX2H0].C(=O)[OX2H0]",
        "reactive acyl or sulfonyl derivative": "[C,S](=O)[Cl,Br,F,S]",
        "other acid": "[C,S,P](=O)[OH,O-]",
        "epoxide or alkyl halide": "[$([O;r3]),$([CX4][Cl,Br,I])]",
        "acid-sensitive acetal": "[CX4]([OX2])[OX2]",
        "enolizable substituted methine": "[CH;X4]-C(=O)",
        "beta-keto ester": "[#6]C(=O)[CX4]C(=O)O",
        "isotopic hydrogen": "[#1;!0*]",
    } for name in _STEPS}
