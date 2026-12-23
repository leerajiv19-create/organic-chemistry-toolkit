"""Net two-water condensations of free ortho-phenylenediamines."""

_QUINOX = "quinoxaline formation with a vicinal dicarbonyl"
_BENZIM = "benzimidazole cyclodehydration with a carboxylic acid"
_STEPS = (_QUINOX, _BENZIM)

# Keep the shared benzene edge (1,2) and its two N atoms (3,4). Both
# orientations of this match matter even when only an isotope breaks symmetry.
_EDGE = "$(c1:c:c:c:c:c:1)"
_DONOR = (f"[NH2;D1;+0:3]-[c;R1;+0;{_EDGE}:1]:"
          "[c;R1;+0:2]-[NH2;D1;+0:4]")
_RESTORED = "[NH2:3]-[c:1]:[c:2]-[NH2:4]"


def _closure(*, acid):
    # Each carbonyl retains H or a carbon substituent. For the acid, OH
    # replaces the entire second carbonyl and both N atoms capture C5.
    if acid:
        partner = "[O;D1;+0:7]=[C;X3;+0;H1,$(C-[#6]):5]-[OH;D1;+0:8]"
        restored = "O=[C:5]-O"
        bridge = "[c:5]"
    else:
        center = "C;X3;+0;H1,$(C(-[#6])-[#6])"
        partner = f"[O;D1;+0:7]=[{center}:5]-!@[{center}:6]=[O;D1;+0:8]"
        restored = "O=[C:5]-[C:6]=O"
        bridge = "[c:5]:[c:6]"

    h = int(acid)
    ring = f"[c:1]1:[c:2]:[nH0:4]:{bridge}:[nH{h}:3]:1"
    forward = f"{partner}.{_DONOR}>>{ring}.[OH2:7].[OH2:8]"
    # Cut only a simple fused ring. A heteroatom directly on a bridge
    # carbon would reconstruct a different acyl derivative.
    site = "c;R1;+0;H1,$(c-!@[#6])"
    cut = (f"[c;R2;+0;{_EDGE}:1]1:[c;R2;+0:2]:[nH0;D2;+0:4]:"
           f"[{site}:5]" + ("" if acid else f":[{site}:6]") +
           f":[nH{h};D2;+0:3]:1")
    return forward, f"{cut}>>{restored}.{_RESTORED}"


def _families():
    yield (
        _QUINOX, *_closure(acid=False),
        "Warm ethanol with mild acid catalysis, then neutralize. Net addition "
        "of one free amino group to each aldehyde or ketone and two dehydrations "
        "give the aromatic ring. Compare hydration and monoimine formation. "
        "Steric and electronic differences can bias either orientation; no ranking.",
        ("CC(=O)C(C)=O", "Nc1ccccc1N"), ("Cc1nc2ccccc2nc1C", "O", "O"),
    )
    yield (
        _BENZIM, *_closure(acid=True),
        "Heat with polyphosphoric acid for acyl activation and dehydration, "
        "then neutralize. Net amidation and intramolecular attack at the same "
        "carbon eliminate two waters overall. Simple mixing risks salt formation; "
        "compare stalled amide and acid-sensitive substituents. Alternative N-H "
        "positions are unranked tautomers, not distinct carbon connectivities.",
        ("CC(=O)O", "Nc1ccccc1N"), ("Cc1nc2ccccc2[nH]1", "O", "O"),
    )


def _restrictions():
    # Guards are evaluated per molecule, so also catch a carbonyl on the
    # diamine or an amine on the electrophile, even below the count limits.
    common = {
        "competing aryl amine": "c[NH2].c[NH2].c[NH2]",
        "amino carbonyl": "c[NH2].C=O",
        "other free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S]);!$([NH2]c)]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "epoxide": "C1CO1",
        "free thiol": "[SH,S-]",
    }
    return {
        _QUINOX: {**common, "additional carbonyl": "C=O.C=O.C=O"},
        _BENZIM: {**common, "additional carbonyl": "C=O.C=O"},
    }
