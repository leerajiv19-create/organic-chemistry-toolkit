"""Adjacent aromatic diacids: distinguish acyl opening and benzylic capture."""

_BASE = "aromatic cyclic anhydride hydrolysis with hydroxide then acid workup"
_WATER = "aromatic cyclic anhydride hydrolysis with water"
_ESTER = "pyridinedicarboxylic anhydride mono-opening with an alcohol"
_ETHER = "benzylic chloride ether formation with a primary alcohol"
_STEPS = (_BASE, _WATER, _ESTER, _ETHER)


def _families():
    # One isolated benzene or pyridine ring, fused to the anhydride only.
    pyridyl = "$(c1ncccc1),$(c1cnccc1),$(c1ccncc1)"
    for name, free, bound, restored, stock, conditions in (
        (_BASE, "OH;D0;-1", "OH;D1;+0", "[OH-:8]", "[OH-]",
         "Aqueous hydroxide, then acid workup supplying the net additional proton. "
         "Limit contact with base when a benzylic chloride is present; hydrolysis "
         "of that chloride can compete."),
        (_WATER, "OH2;D0;+0", "OH;D1;+0", "[OH2:8]", "O",
         "Open the anhydride with water. Check competing solvolysis at benzylic halides."),
        (_ESTER, "OH;D1;+0;$(O-[CX4;!H0])", "O;D2;+0;$(O-[CX4;!H0])", "[OH:8]", "CO",
         "One equivalent of primary or secondary alcohol under dry, mild conditions, "
         "then work up. Compare both half-esters. Benzylic substitution can compete; "
         "avoid forcing conditions for diester formation."),
    ):
        ring = pyridyl if name == _ESTER else "$(c1ccccc1)," + pyridyl
        closed = f"[c;R2;+0;{ring}:3]:[c;R2;+0;{ring}:4]"
        opened = closed.replace("R2", "R1")
        head = "[C;X3;+0:1](=[O;D1;+0:2])-"
        tail = "-[C;X3;+0:5](=[O;D1;+0:6])-"
        cyclic = "[C;X3;+0:1]1(=[O;D1;+0:2])-" + closed + tail + "[O;D2;+0:7]-1"
        acid = head + opened + tail + "[OH;D1;+0:7]"
        incoming = "[OH0:8]" if name == _ESTER else "[OH+0:8]"
        yield (
            name,
            cyclic + f".[{free}:8]>>" + incoming + "-[C:1](=[O:2])-[c:3]:[c:4]-[C:5](=[O:6])-[OH:7]",
            f"[{bound}:8]-!@" + acid + ">>[C:1]1(=[O:2])-[c:3]:[c:4]-[C:5](=[O:6])-[OH0:7]-1."
            + restored,
            conditions + " The bridge oxygen stays on one acyl group. The incoming oxygen "
            "is drawn at the attacked group. No acyl preference or isotope exchange modeled.",
            ("O=C1OC(=O)c2ncccc21", stock),
            ("O=C(O)c1cccnc1C(=O)" + ("OC" if name == _ESTER else "O"),),
        )

    site = "[CH2;D2;+0;$(C-c1ccccc1),$(C-c1ncccc1),$(C-c1cnccc1),$(C-c1ccncc1):1]"
    alcohol = "[$([CH3]),$([CH2]-[#6]);X4;+0:4]"
    yield (
        _ETHER,
        site + "-[Cl;D1;+0:2].[OH;D1;+0:3]-" + alcohol
        + ">>[C:1]-[OH0:3]-[C:4].[ClH:2]",
        site + "-!@[O;D2;+0:3]-" + alcohol + ">>[C:1]Cl.[OH:3]-[C:4]",
        "Use excess primary alcohol and sufficient base to neutralize any acids "
        "and form alkoxide. Displace chloride at benzylic CH2, then acidify. "
        "HCl denotes formal acid before base capture. Compare hydrolysis, "
        "carboxylate alkylation and pyridine N-alkylation. No preference implied.",
        ("ClCc1ccccc1", "CCO"), ("CCOCc1ccccc1", "Cl"),
    )


def _restrictions():
    common = {
        "free amine or NH": "[NH,NH2,nH,$([N;X3;!$(NC=O)])]",
        "sulfur nucleophile": "[SX2]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "epoxide": "[O;r3]",
        "aldehyde or ketone": "[$([CH]=O),$(C(=O)([#6])[#6])]",
        "additional ester": "C(=O)O[CX4,c]",
        "multiple alkyl halides": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "alkyl bromide or iodide": "[CX4][Br,I]",
    }
    opening = {**common, "additional anhydride": "C(=O)OC(=O).C(=O)OC(=O)",
               "free acid": "[C,S,P](=O)[OH]", "alcohol on anhydride": "[OH].C(=O)OC(=O)"}
    alcohol = {"charged partner": "[!+0]", "multiple alcohols": "[OH][CX4].[OH][CX4]",
               "halohydrin": "[CX4]Cl.[OH][CX4]"}
    return {
        _BASE: {**opening, "other charge": "[!+0;!$([OH-;D0])]"},
        _WATER: {**opening, "charged partner": "[!+0]"},
        _ESTER: {**opening, **alcohol},
        _ETHER: {**common, **alcohol, "anhydride": "C(=O)OC(=O)",
                 "ortho acid can cyclize": "ClCc:cC(=O)[OH]",
                 "phenol": "c[OH]", "hydroxy acid": "[OH][CX4].C(=O)[OH]",
                 "active methylene": "C(=O)[CH,CH2]C(=O)",
                 "sulfonic or phosphoric acid": "[S,P](=O)[OH]",
                 "sulfonate leaving group": "[CX4]OS(=O)=O"},
    }
