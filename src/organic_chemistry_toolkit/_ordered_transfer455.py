"""Two-stage acyl transfers through explicit, separately replayable intermediates."""

_NCS = "acyl isothiocyanate formation from acyl chloride and thiocyanate"
_ACTIVATE = "alcohol activation with carbonyldiimidazole"
_CAPTURE = "imidazolyl carbonate aminolysis with a primary amine"
_STEPS = (_NCS, _ACTIVATE, _CAPTURE)


def _families():
    acyl = "[C;D3;+0;$(C-[#6]):1](=[O;D1;+0:2])"
    yield (
        _NCS,
        acyl + "-[Cl;D1;+0:3].[N;D1;+0:4]#[C;D2;+0:5]-[S-;D1;H0:6]"
        ">>[C:1](=[O:2])-[N:4]=[C:5]=[S+0:6].[Cl-:3]",
        acyl + "-!@[N;X2;+0:4]=[C;X2;+0:5]=[S;D1;+0:6]"
        ">>[C:1](=[O:2])Cl.[N:4]#[C:5]-[S-:6]",
        "Thiocyanate ion in dry acetone, warming as needed. Net acyl "
        "isothiocyanate formation; S-acylation and rearrangement can intervene. "
        "Check conversion before adding amine to avoid direct amide formation. "
        "Chloride is explicit; the counterion is omitted.",
        ("CC(=O)Cl", "N#C[S-]"), ("CC(=O)N=C=S", "[Cl-]"),
    )

    # Keep the departing and retained imidazole rings intact. No assumption
    # is made about which ring leaves when they differ by an isotope.
    im = "[n;D3;+0;$(n1[cH]n[cH][cH]1):{}]"
    alcohol = "[CX4;!H0;+0:1]-[OH;D1;+0:2]"
    carbonate = "[CX4;!H0;+0:1]-[O;D2;+0:2]-[C;D3;+0:3](=[O;D1;+0:4])-"
    yield (
        _ACTIVATE,
        alcohol + ".[C;D3;+0:3](=[O;D1;+0:4])(-" + im.format(5) + ")-" + im.format(6)
        + ">>[C:1]-[OH0:2]-[C:3](=[O:4])-[n:5].[nH:6]",
        carbonate + im.format(5) + ">>[C:1]-[OH:2].[C:3](=[O:4])(-[n:5])-n1ccnc1",
        "Activate a primary or secondary alcohol with carbonyldiimidazole "
        "(CDI) under dry conditions. Form the imidazolyl carbonate before "
        "adding amine. Check competing carbonate formation and residual CDI. "
        "With a remote Boc-protected amine, avoid strong base and check for N-acylation.",
        ("CCO", "O=C(n1ccnc1)n1ccnc1"), ("CCOC(=O)n1ccnc1", "c1cnc[nH]1"),
    )
    yield (
        _CAPTURE,
        carbonate + im.format(5) + ".[NH2;D1;+0:6]-[CX4,c;+0:7]"
        ">>[C:1]-[O:2]-[C:3](=[O:4])-[NH:6]-[*:7].[nH:5]",
        carbonate + "!@[NH;D2;+0:6]-[CX4,c;+0:7]"
        ">>[C:1]-[O:2]-[C:3](=[O:4])n1ccnc1.[NH2:6]-[*:7]",
        "Add the free primary amine to preformed imidazolyl carbonate. "
        "Nucleophilic acyl substitution releases imidazole. Check hydrolysis "
        "and competing acylation; no substitution at the alcohol carbon. "
        "If a remote Boc group is present, verify that it remains intact.",
        ("CCOC(=O)n1ccnc1", "CN"), ("CCOC(=O)NC", "c1cnc[nH]1"),
    )


def _restrictions():
    common = {
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "[O;r3]",
        "sulfonyl halide": "S(=O)(=O)[Cl,F,Br]",
        "free acid": "[C,S,P](=O)[OH]",
        "thiol": "[SH]",
        "Michael acceptor": "C=CC(=O)",
        "anhydride": "C(=O)OC(=O)",
        "isocyanate or isothiocyanate": "N=C=[O,S]",
    }
    boc = "[NH;D2]([CX4])C(=O)OC([CH3])([CH3])[CH3]"
    other = "[C;!$(C(=O)([NH][CX4])OC([CH3])([CH3])[CH3])]=O"
    cdi = {**common, "charged partner": "[!+0]", "acyl halide": "C(=O)[F,Cl,Br,I]",
           "aromatic NH": "[nH]"}
    return {
        _NCS: {**common, "competing nucleophile": "[NH,NH2,nH,OH]",
               "multiple acyl halides": "C(=O)[F,Cl,Br,I].C(=O)[F,Cl,Br,I]",
               "other charge": "[!+0;!$([S-]C#N)]"},
        _ACTIVATE: {**cdi, "multiple carbonyls": "C=O.C=O",
                    "protic nitrogen": f"[NH,NH2;!$({boc})]", "multiple hydroxyls": "[OH].[OH]",
                    "nearby carbamate NH": "[NH]~*~*~[OH]", "six-membered closure": "[NH]~*~*~*~[OH]"},
        _CAPTURE: {**cdi, "multiple carbonyls": f"{other}.{other}",
                   "multiple carbamates": "C=O.C=O.C=O",
                   "nearby carbamate NH": "[NH]~*~*~OC(=O)n",
                   "six-membered closure": "[NH]~*~*~*~OC(=O)n",
                   "competing hydroxyl": "[OH]", "multiple NH sites": "[NH,NH2].[NH,NH2]",
                   "amine on activated carbonate": "[NH2].OC(=O)n",
                   "aldehyde or ketone": "[$([CH]=O),$(C(=O)([#6])[#6])]"},
    }
