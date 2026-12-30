"""Net transformations of vicinal amino alcohols."""

_RELEASE = "N-Boc oxazolidine hydrolysis and Boc removal"
_CLOSURE = "2-aminooxazoline from a beta-amino alcohol and cyanogen bromide"
_STEPS = (_RELEASE, _CLOSURE)


def _families():
    # Both edits retain the N-C-C-O backbone, including its local geometry.
    # Exclude hemiaminals and geminal diols; restrict to an acyclic backbone.
    def backbone(rings):
        carbon = f"[CX4;R{rings};!$(C(-[!#6])-[!#6])"
        return carbon + ":2]-" + carbon + ":3]"

    free = "[NH2;D1;+0:1]-" + backbone(0) + "-[OH;D1;+0:4]"
    chain = "[*:2]-[*:3]"
    yield (
        _RELEASE,
        "[N;D3;+0:1]1(-[C:6](=[O:7])-[O:8]-[C:9](-[CH3:10])(-[CH3:11])-[CH3:12])-"
        + backbone(1) + "-[O;D2;+0:4]-[CX4;R1;!$(C(-[!#6])(-[!#6])-[!#6]):5]-1"
        ">>[NH2:1]-" + chain + "-[OH:4].[C:5]=O.[O:7]=[C:6]=[O:8]."
        "O-[C:9](-[CH3:10])(-[CH3:11])-[CH3:12]",
        free + ">>[NH0:1]1(C(=O)OC(C)(C)C)-" + chain + "-[OH0:4]C1(C)C",
        "Aqueous acid opens the N,O-acetal and cleaves Boc; neutralize to the free "
        "amino alcohol. Net two waters; tert-butanol represents hydrated isobutene. "
        "Check other acid-sensitive groups and incomplete deprotection. Reverse "
        "proposes the acetone-derived mask only.",
        ("CC(C)(C)OC(=O)N1C(C)COC1(C)C",), ("NC(C)CO", "CC(C)=O", "O=C=O", "CC(C)(C)O"),
    )
    yield (
        _CLOSURE,
        free + ".[Br;D1;+0:7]-[C:5]#[N;D1;+0:6]>>[NH0:1]1-" + chain
        + "-[OH0:4]-[C:5]=1-[NH2:6].[BrH:7]",
        "[N;D2;+0:1]1-" + backbone(1) + "-[O;D2;+0:4]-[C;R1:5]=1-[NH2;D1;+0:6]"
        ">>[NH2:1]-" + chain + "-[OH:4].Br-[C:5]#[NH0:6]",
        "Free primary amino alcohol and cyanogen bromide with acid scavenger. "
        "N-cyanation then intramolecular O addition and proton transfer give the "
        "neutral 2-amino tautomer after workup. HBr is formal. Check incomplete "
        "closure, competing nucleophiles and hydrolysis.",
        ("NC(C)CO", "BrC#N"), ("NC1=NC(C)CO1", "Br"),
    )


def _restrictions():
    common = {"charged site": "[!+0]", "epoxide": "[O;r3]", "peroxide": "OO",
              "alkyl halide": "[CX4][Cl,Br,I]", "acyl halide": "C(=O)[Cl,Br,F]",
              "sulfonyl halide": "S(=O)(=O)[Cl,Br,F]"}
    return {
        _RELEASE: {**common, "another Boc or tert-butyl ester": "C(=O)OC(C)(C)C.C(=O)OC(C)(C)C",
                   "additional acetal": "O[CX4]O", "silyl ether": "O[Si]",
                   "additional carbonyl": "C=O.C=O"},
        _CLOSURE: {**common, "additional amine": "[NH2].[NX3;!$(NC=O);!$(NS(=O)=O)]",
                   "additional hydroxyl": "[OH].[OH]", "thiol or sulfide": "[SX2,SH]",
                   "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
                   "pyridine-like nitrogen": "[nH0;+0]"},
    }
