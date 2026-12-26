"""Conditional directed C–H metalation, then an explicit tertiary formamide."""

# The carbonyl H is retained. The amine fragment is attached to mapped N
# throughout, including any isotopes on its alkyl arms.
_DONORS = (
    ("DMF", "N(C)C", "N([CH3])[CH3]"),
    ("N-formylpiperidine", "N1CCCCC1", "N1[CH2][CH2][CH2][CH2][CH2]1"),
)
_BENZYL = "benzyl alcohol directed ortho formylation"
_AZOLE = "N-alkylimidazole C2 formylation"
_STEPS = tuple(f"{site} with {label}" for site in (_BENZYL, _AZOLE) for label, *_ in _DONORS)


def _families():
    # Starting at the carbon to be metalated avoids encoding a fixed
    # direction around an unsymmetrically substituted ring.
    sites = (
        (_BENZYL, "c1:c(-[CH2]-[OH]):c:c:c:c:1",
         "OCc1ccccc1", "O=Cc1ccccc1CO",
         "First form the lithium alkoxide; further strong base is required for "
         "directed ortho lithiation in dry ether. Compare both free ortho sites, "
         "benzylic metalation and O capture. The open aldehyde can cyclize to a hemiacetal."),
        (_AZOLE, "c1:[n;D2]:c:c:[n;D3](-[CX4]):1",
         "Cn1cncc1", "Cn1c(C=O)ncc1",
         "Assume selective low-temperature C2 metalation with a hindered lithium "
         "amide in dry THF. In a fully N-alkylated xanthine this position is C8. "
         "Check other acidic sites, ring opening and addition to any ring carbonyl."),
    )
    for site, environment, feed, product, note in sites:
        anchor = f";R1;+0;$({environment}):1]"
        for label, fragment, query in _DONORS:
            yield (
                f"{site} with {label}",
                "[cH" + anchor + ".[CH;D2;+0:2](=[O;D1;+0:3])-[N;D3;+0;$(" + query + "):4]"
                ">>[cH0:1]-[CH:2]=[O:3].[NH:4]",
                "[cH0" + anchor + "-[CH;D2;+0:2]=[O;D1;+0:3]"
                ">>[cH:1].[CH:2](=[O:3])" + fragment,
                note + f" Add {label} only after metalation. The carbon nucleophile attacks "
                "the formamide carbonyl. Aqueous workup releases the aldehyde and "
                "secondary amine, drawn neutral. No site preference assigned.",
                (feed, "O=C" + fragment), (product, fragment),
            )


def _restrictions():
    blocked = {
        "charged species": "[!+0]",
        "additional protic group": "[NH,NH2,nH,SH]",
        "halide or competing electrophile": "[F,Cl,Br,I,S,P,Si,$([O;r3]),$(O-O),$(C#N)]",
        "other carbonyl": "[C;!$([CH](=O)N)]=O",
        "formamide on substrate": "c.[CH](=O)N",
        "additional amine": "[N;!$(NC=O)]",
    }
    rules = {}
    for name in _STEPS:
        if name.startswith(_BENZYL):
            rules[name] = {**blocked, "unsaturated side chain": "C=,#C",
                           "second hydroxyl": "[OH].[OH]", "other directing group": "[n,o,$([O;D2])]",
                           "fused arene": "[c;R2]"}
        else:
            rules[name] = {**blocked, "unsaturated side chain": "C#C",
                           "other oxygen": "[OH,o,$([O;D2])]",
                           "unsupported ring carbonyl": "[c;!$(c(:n)=O)]=O",
                           "additional imidazole": "n1cncc1.n1cncc1"}
    return rules
