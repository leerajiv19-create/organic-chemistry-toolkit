"""Net C-aroylation of an unfused N-alkylpyrrole from explicit stock."""

_STEPS = ("N-alkylpyrrole C-acylation with an aromatic acyl chloride",)


def _families():
    # Root both walks at the reacting C. One rule keeps alpha and beta
    # alternatives together without rebuilding the ring or its substituents.
    n = "[nH0;D3;R1;+0](-!@[CX4;+0])"
    c = "[c;R1;+0]"
    sites = f"$(c1:{n}:{c}:{c}:{c}:1),$(c1:{c}:{n}:{c}:{c}:1)"
    free = f"[cH;D2;R1;+0;{sites}:1]"
    occupied = f"[cH0;D3;R1;+0;{sites}:1]"
    aroyl = "[C;X3;+0;$(C-c1ccccc1):2](=[O;D1;+0:3])"
    yield (
        _STEPS[0],
        free + "." + aroyl + "-[Cl;D1;+0:4]>>[cH0:1]-[C:2](=[O:3]).[ClH:4]",
        occupied + "-!@" + aroyl + ">>[cH:1].[C:2](=[O:3])-Cl",
        "Assume one equivalent of aroyl chloride, mild Lewis acid activation "
        "in cold, dry dichloromethane, then aqueous workup. Net aromatic "
        "substitution: ring pi attack at the acyl carbon and loss of the site "
        "proton restore aromaticity; HCl is formal. Compare open alpha and beta "
        "sites without ranking. A ring ketone or carboxylic acid can deactivate "
        "the ring and bind the activator; check competing O-acylation (mixed "
        "anhydride), need for acid protection, decarboxylation and polymerization. "
        "A chloroacetyl group requires separate verification of C-Cl survival.",
        ("Cn1cccc1C(=O)O", "O=C(Cl)c1ccc(F)cc1"),
        ("Cn1c(C(=O)c2ccc(F)cc2)ccc1C(=O)O", "Cl"),
    )


def _restrictions():
    # Restrictions apply to each stock molecule separately. Permit one
    # pre-existing ring carbonyl, never a second donor on either partner.
    return {_STEPS[0]: {
        "charged group": "[!+0]",
        "other nitrogen": "[N,nH,nD2]",
        "multiple ring nitrogens": "n.n",
        "pyrrolic acyl chloride": "n.C(=O)Cl",
        "multiple carbonyls": "C=O.C=O",
        "unsupported carbonyl": "[C;!$(C(=O)Cl);!$(C(=O)([OH,#6])-[c;r5])]=O",
        "free alcohol or phenol": "[OH;!$(OC=O)]",
        "sulfur or aromatic oxygen": "[#16,o]",
        "acid-sensitive group": "[$([O;r3]),$(C([O])[O]),$(O-O)]",
        "alkyl halide except ring chloroacetyl": "[CX4;!$([CH2](Cl)C(=O)[c;r5])][Cl,Br,I]",
        "nonaromatic unsaturation": "C=,#C",
    }}
