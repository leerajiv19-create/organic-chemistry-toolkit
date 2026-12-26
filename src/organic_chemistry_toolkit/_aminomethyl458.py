"""Intermolecular Mannich capture via a neutral N-hydroxymethyl intermediate."""

_FORM = "secondary amine hydroxymethylation with formaldehyde"
_CAPTURE = "Mannich aminomethylation of a phenol or hydroxypyridone"
_STEPS = (_FORM, _CAPTURE)


def _families():
    amine = "[NH;D2;+0;$(N(-[CX4])-[CX4]):1]"
    donor = "[N;D3;+0;$(N(-[CX4])(-[CX4])-[CX4]):1]-[CH2;D2;+0:2]"
    hemiaminal = donor + "-[OH;D1;+0:3]"
    yield (
        _FORM,
        amine + ".[CH2;D1;+0:2]=[O;D1;+0:3]>>[NH0:1]-[CH2:2]-[OH:3]",
        hemiaminal + ">>[NH:1].[CH2:2]=[O:3]",
        "Combine a secondary dialkylamine with formaldehyde. Reversible addition "
        "and proton transfer give an N-hydroxymethyl species in equilibrium. "
        "This intermediate need not be isolable. Avoid excess amine and aminal formation.",
        ("CNC", "C=O"), ("CN(C)CO",),
    )

    # Ring queries start at the atom being substituted. C4 and C6 of
    # N-substituted 3-hydroxy-2-pyridones are ortho and para to the OH.
    sites = ("$(c1c([OH])cccc1),$(c1ccc([OH])cc1),"
             "$(c1c([OH])c(=O)[n;D3]cc1),$(c1ccc([OH])c(=O)[n;D3]1),"
             "$(O-c1ccccc1),$(O-c1c(=O)[n;D3]ccc1)")
    yield (
        _CAPTURE,
        hemiaminal + ".[H1;+0;" + sites + ":4]>>[N:1]-[CH2:2]-[*H0:4].[OH2:3]",
        donor + "-!@[H0;+0;" + sites + ":4]>>[N:1]-[CH2:2]O.[*H:4]",
        "Under mildly acidic conditions the N-hydroxymethyl partner can lose "
        "water to form a methylene iminium ion. Compare ortho/para carbon "
        "capture with reversible oxygen capture. Deprotonation restores the "
        "neutral product. O-adducts can hydrolyze; no site preference or "
        "isolability is implied. Further substitution can compete.",
        ("CN(C)CO", "Oc1ccccc1"), ("CN(C)Cc1ccccc1O", "O"),
    )


def _restrictions():
    common = {
        "charged input": "[!+0]",
        "thiol": "[SH]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "[O;r3]",
        "aziridine": "[N;r3]",
        "peroxide": "OO",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "isothiocyanate": "N=C=S",
        "additional aliphatic nitrogen": "N.N",
        "unprotected aromatic nitrogen": "[nH]",
        "competing imine": "C=N",
    }
    return {
        _FORM: {**common, "free hydroxyl": "[OH]", "additional carbonyl": "[C;!H2]=O"},
        _CAPTURE: {**common, "multiple hydroxyl groups": "[OH].[OH]",
                   "free amine": "[NH,NH2]", "additional carbonyl": "C=O",
                   "amine on aromatic partner": "N.c[OH]"},
    }
