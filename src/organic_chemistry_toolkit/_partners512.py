"""Site-limited capture by secondary amines and phenoxides."""

_UREA = "limiting aryl isocyanate addition to a secondary diamine"
_QUINOLONE = "7-fluoroquinolone ester substitution with a cyclic secondary amine"
_ETHER = tuple(f"phenoxide substitution of an alpha-{label} tertiary amide"
               for label in ("chloro", "bromo"))
_STEPS = (_UREA, _QUINOLONE, *_ETHER)


def _families():
    amide = "[C;$(C(=O)N([CX4])[CX4]),$(C(=O)N([CX4])O[CX4]):3](=[O:4])"
    for name, x in zip(_ETHER, ("Cl", "Br")):
        feed = "[CX4;H2,H3:1]-[C@H;R0:2](-" + amide + ")-"
        bound = "[CX4;H2,H3:1]-[C@@H;R0:2](-" + amide + ")-"
        yield (
            name,
            feed + f"[{x}:5].[OH:6]-[c:7]>>[C:1]-[C@@H:2](-[C:3](=[O:4]))-[OH0:6]-[c:7].[*H:5]",
            bound + "[O;D2:6]-[c:7]>>[C:1]-[C@H:2](-[C:3](=[O:4]))-" + x + ".[OH:6]-[c:7]",
            "Use limiting haloamide with excess phenol and carbonate in polar aprotic "
            "solvent. Backside substitution inverts the alpha center. Check elimination, "
            "epimerization, multiple O sites and further alkylation. HX is formal.",
            ("CC(" + x + ")C(=O)N(C)C", "Oc1ccccc1"), ("CC(Oc1ccccc1)C(=O)N(C)C", x),
        )
    # Both NH sites must belong to the same feed. Let either nitrogen attack.
    site = "$(N(-[CX4])-[CX4,c])"
    pair = f"([NH;D2;+0;{site}:1].[NH;D2;+0;{site}:5])"
    donor = "[N;D2;+0;$(N-c):2]=[C:3]=[O:4]"
    product = f"([NH0;D3;+0;{site}:1]-!@[C:3](=[O:4])-[NH;$(N-c):2].[NH;D2;+0;{site}:5])"
    yield (
        _UREA, pair + "." + donor + ">>([NH0:1]-[C:3](=[O:4])-[NH:2].[NH:5])",
        product + ">>([NH:1].[NH:5]).[NH0:2]=[C:3]=[O:4]",
        "Add limiting aryl isocyanate to excess free diamine under dry neutral "
        "conditions. Check both nitrogen sites, bis-addition, ester aminolysis and "
        "donor hydrolysis. Isolate the mono-adduct; no site preference assigned.",
        ("CNCCNC", "O=C=Nc1ccccc1"), ("CNCCN(C)C(=O)Nc1ccccc1",),
    )
    # C7 lies para to the fusion carbon adjacent to the 4-oxo group.
    ipso = "[c;D3;$(c1cc2n(-[CX4])cc(-C(=O)O[CX4])c(=O)c2cc1):1]"
    ring = "$(N(-@[CX4])-@[CX4])"
    yield (
        _QUINOLONE,
        ipso + f"-[F:2].[NH;D2;+0;{ring}:3]>>[c:1]-[NH0:3].[FH:2]",
        ipso + f"-!@[NH0;D3;+0;{ring}:3]>>[c:1]F.[NH:3]",
        "Use the free cyclic amine with mild base in polar solvent. Model the "
        "C7 substitution branch only. Compare other fluorinated sites, further "
        "substitution, ester aminolysis and competing alcohol O attack. Avoid "
        "strong alkoxide conditions. Formal HF is captured by base.",
        ("CCOC(=O)c1cn(CC)c2cc(F)c(F)cc2c1=O", "C1CNCC1"),
        ("CCOC(=O)c1cn(CC)c2cc(N3CCCC3)c(F)cc2c1=O", "F"),
    )


def _restrictions():
    common = {
        "charged atom": "[!+0]", "explicit hydrogen": "[#1]",
        "protic competitor": "[SH,nH,NH2]", "epoxide": "[O;r3]",
        "alkyl halide": "[CX4][Cl,Br,I]", "acyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "activated alkene": "C=C-C=O", "sulfonate": "OS(=O)=O",
    }
    return {
        **{name: {
            **{k: v for k, v in common.items() if k != "alkyl halide"},
            "secondary amine or amide": "[NH]", "alkylamine": "[NX3;!$(NC=O)]",
            "other hydroxyl": "[OH;!$(Oc)]", "additional phenol": "[OH].[OH].[OH]",
            "phenol on halide": "[OH].[CX4][Br,Cl]", "multiple halides": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
            "additional carbonyl": "C=O.C=O",
        } for name in _ETHER},
        _UREA: {
            **common, "hydroxyl": "[OH]", "third NH": "[NH].[NH].[NH]",
            "amine on donor": "[NH].N=C=O", "multiple donors": "N=C=O.N=C=O",
            "isothiocyanate": "N=C=S",
        },
        _QUINOLONE: {
            **common, "other hydroxyl": "[OH;!$(O[CX4])]", "several hydroxyls": "[OH].[OH]",
            "amine on arene": "[NH].cF", "isocyanate": "N=C=O",
            "additional NH except piperazine": "[NH;!$(N1[CH2][CH2][NH][CH2][CH2]1)].[NH]",
            "multiple piperazines": "[NH].[NH].[NH]",
        },
    }
