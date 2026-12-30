"""Net pyrazole cyclocondensations and thiolate or phenoxide displacement on azines."""

_PYRAZOLE = "pyrazole from a beta-dimethylamino enal or enone"
_CLOSURES = (
    _PYRAZOLE + " (NH by beta carbon)",
    _PYRAZOLE + " (NH by carbonyl carbon)",
    "N-substituted " + _PYRAZOLE + " (NR by beta carbon)",
    "N-substituted " + _PYRAZOLE + " (NR by carbonyl carbon)",
)
_HALIDES = (("F", "fluoro"), ("Cl", "chloro"), ("Br", "bromo"))
_SUBSTITUTIONS = tuple(f"activated {prefix}azine substitution with a thiol"
                       for _, prefix in _HALIDES)
_PHENOXIDES = tuple(f"activated {prefix}azine substitution with a phenol"
                    for _, prefix in _HALIDES)
_SULFONE = "methylsulfonyl azine substitution with a phenol"
_FLUORO_ETHER = "activated aryl fluoride substitution with a phenolic oxygen"
_STEPS = (*_CLOSURES, *_SUBSTITUTIONS, *_PHENOXIDES, _SULFONE, _FLUORO_ETHER)


def _aryl_site():
    from ._advanced_families import _activated_ipso

    group = "[$(C#N),$([N+](=O)[O-]),$([CH]=O),$(C(=O)O[CX4]),$(S(=O)(=O)[#6])]"
    return _activated_ipso(f"c1ccccc1-{group}", f"c1ccc(-{group})cc1")


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    # Chain 1-2-3 retains its substituents and H counts. Only H or carbon
    # may fill each spare valence; exclude esters, amides and cyclic enones.
    chain = ("[C;X3;+0;H1,$(C(-[#6])-[#6]):1](=[O;D1;+0:4])-!@"
             "[C;X3;+0;H1,$(C(-[#6])(-[#6])=[#6]):2]=!@"
             "[C;X3;+0;H1,$(C-[#6]):3]-!@[N;D3;+0:5]"
             "(-[CH3;D1;+0:6])-[CH3;D1;+0:7]")
    ring = ("[c;+0;H1,$(c-!@[#6]):1]1:[c;+0;H1,$(c-!@[#6]):2]:"
            "[c;+0;H1,$(c-!@[#6]):3]:")
    # 8 is next to the former beta carbon; 9 is next to the former C=O.
    # Both N atoms come from hydrazine, never from the departing amine.
    for name, substituted, by_beta, product in (
        (_CLOSURES[0], False, True, "Cc1cc[nH]n1"),
        (_CLOSURES[1], False, False, "Cc1ccn[nH]1"),
        (_CLOSURES[2], True, True, "Cc1ccn(C)n1"),
        (_CLOSURES[3], True, False, "Cc1ccnn1C"),
    ):
        nh = "[NH;D2;+0;$(N-[CX4,c]):{}]" if substituted else "[NH2;D1;+0:{}]"
        nr = "[nH0;D3;+0;$(n-!@[CX4,c]):{}]" if substituted else "[nH;D2;+0:{}]"
        first, second = (8, 9) if by_beta else (9, 8)
        hydrazine = nh.format(first) + f"-[NH2;D1;+0:{second}]"
        query = {first: nr.format(first), second: f"[nH0;D2;+0:{second}]"}
        h = {first: int(not substituted), second: 0}
        yield (
            name,
            chain + "." + hydrazine +
            f">>[c:1]1:[c:2]:[c:3]:[nH{h[8]}:8]:[nH{h[9]}:9]:1"
            ".[OH2:4].[NH:5](-[C:6])-[C:7]",
            ring + query[8] + ":" + query[9] + ":1"
            ">>[C:1](=O)-[C:2]=[C:3]-N(C)C."
            f"[NH{1 if substituted else 2}:{first}]-[NH2:{second}]",
            "Free hydrazine derivative in warm ethanol. Net carbonyl condensation "
            "and beta substitution, losing water and dimethylamine; order unresolved. "
            "Compare incomplete condensation and both N orientations. NH drawings "
            "are tautomers; N-substituted regioisomers are unranked. Reverse omits E/Z.",
            ("CC(=O)C=CN(C)C", "CNN" if substituted else "NN"), (product, "O", "CNC"),
        )

    # Separate halides so reverse search can propose exact stock for each.
    site = _activated_ipso(*_AZINE_ACTIVATION)
    for name, (halogen, _) in zip(_SUBSTITUTIONS, _HALIDES):
        yield (
            name,
            site + f"-[{halogen};D1;+0:2].[SH;D1;+0:3]-[CX4,c;+0:4]"
            ">>[c:1]-[SH0:3]-[*:4].[*H:2]",
            site + f"-!@[S;D2;X2;+0:3]-[CX4,c;+0:4]>>[c:1]{halogen}.[SH:3]-[*:4]",
            "Thiol and carbonate in a polar aprotic solvent. Net thiolate SNAr "
            "ortho or para to ring N, cyano or nitro; HX represents acid before base capture. "
            "Compare eligible sites, further displacement and disulfide formation. "
            "A ring amino group can reduce activation or compete in substitution. "
            "No site preference assigned.",
            (halogen + "c1ccncc1", "CCS"), ("CCSc1ccncc1", halogen),
        )

    # Keep the original phenolic C-O bond; exclude hydroxypyridine tautomers.
    phenyl = "[c;+0;$(c1ccccc1):4]"
    for name, (halogen, _) in zip(_PHENOXIDES, _HALIDES):
        yield (
            name,
            site + f"-[{halogen};D1;+0:2].[OH;D1;+0:3]-" + phenyl +
            ">>[c:1]-[OH0:3]-[c:4].[*H:2]",
            site + "-!@[O;D2;X2;+0:3]-!@" + phenyl +
            f">>[c:1]{halogen}.[OH:3]-[c:4]",
            "Phenol and carbonate in a polar aprotic solvent. Net phenoxide SNAr "
            "ortho or para to ring N, cyano or nitro. HX represents acid before "
            "base capture. Compare eligible sites and further displacement; no "
            "site preference assigned.",
            (halogen + "c1ccccn1", "Cc1ccc(O)cc1"), ("Cc1ccc(Oc2ccccn2)cc1", halogen),
        )

    from ._advanced_families import _AZINE_SITES

    azine = _activated_ipso(*_AZINE_SITES)
    yield (
        _SULFONE,
        azine + "-[S;D4;+0:2](=[O:5])(=[O:6])-[CH3:7].[OH;D1;+0:3]-" + phenyl +
        ">>[c:1]-[OH0:3]-[c:4].[S:2](=[O:5])(-[OH:6])-[CH3:7]",
        azine + "-!@[O;D2;X2;+0:3]-!@" + phenyl +
        ">>[c:1]S(=O)(=O)C.[OH:3]-[c:4]",
        "Phenoxide attack at the azine carbon ortho or para to ring N. "
        "Methanesulfinate leaves; methanesulfinic acid denotes formal acid workup. "
        "Check competing ester exchange and hydrolysis. No site preference assigned.",
        ("CS(=O)(=O)c1ccncc1", "Oc1ccccc1"), ("c1ccc(Oc2ccncc2)cc1", "CS(=O)O"),
    )
    # Ring nitrogens only meta to the hydroxyl: avoid lactam/lactim
    # ambiguities of 2- and 4-hydroxypyridines. Retain the donor C-O bond.
    donor = "[c;+0;$(c1c[c,n]c[c,n]c1):4]"
    aryl = _aryl_site()
    yield (
        _FLUORO_ETHER,
        aryl + "-[F;D1;+0:2].[OH;D1;+0:3]-" + donor +
        ">>[c:1]-[OH0:3]-[c:4].[FH:2]",
        aryl + "-!@[O;D2;X2;+0:3]-!@" + donor + ">>[c:1]F.[OH:3]-[c:4]",
        "Phenol or meta-hydroxyazine with carbonate in polar aprotic medium. "
        "Net O-arylation ortho or para to formyl, cyano, nitro, alkoxycarbonyl "
        "or a sulfone on the same benzene ring. Keep the "
        "sulfone attached. Check ester exchange and hydrolysis. "
        "HF is formal before base capture. Compare O/N attack and further substitution; "
        "no preferred product assigned.",
        ("N#Cc1ccc(F)cc1", "Oc1cccnc1"), ("N#Cc1ccc(Oc2cccnc2)cc1", "F"),
    )


def _restrictions():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    haloazine = _activated_ipso(*_AZINE_ACTIVATION) + "-[F,Cl,Br]"
    common = {
        "alkyl halide": "[CX4][Cl,Br,I]",
        "epoxide": "C1CO1",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
    }
    closure = {
        **common,
        "additional carbonyl": "C=O.C=O",
        "nitrile": "C#N",
        "additional hydrazine": "NN.NN",
        "competing azine displacement": haloazine,
    }
    substitution = {
        **common,
        "multiple thiols": "[SH].[SH]",
        "amine on thiol": "[SH].[NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
        "free alkylamine": "[CX4][NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
        "phenol": "c[OH]",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
        "Michael acceptor": "C=C-C=O",
        "thiol on haloazine": "[SH]." + haloazine,
    }
    phenoxide = {
        **common,
        "free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
        "free thiol": "[SH,S-]",
        "free acid": "[C,S](=O)[OH]",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
        "multiple hydroxyls": "[OH].[OH]",
        "hydroxyl on haloazine": "[OH]." + haloazine,
        "Michael acceptor": "C=C-C=O",
    }
    oxygen_rules = {}
    for name, (halogen, _) in zip(_PHENOXIDES, _HALIDES):
        others = ",".join(x for x in ("F", "Cl", "Br", "I") if x != halogen)
        oxygen_rules[name] = {**phenoxide, "competing activated halide":
                              _activated_ipso(*_AZINE_ACTIVATION) + f"-[{others}]"}
    competing = {
        **phenoxide,
        "protic nitrogen": "[nH,NH,NH2]",
        "activated azine halide": haloazine,
        "other activated aryl halide": _aryl_site() + "-[Cl,Br,I]",
    }
    oxygen_rules[_SULFONE] = {
        **competing, "activated aryl fluoride": _aryl_site() + "-F",
        "hydroxy sulfone": "[OH].cS(=O)(=O)C",
    }
    oxygen_rules[_FLUORO_ETHER] = {
        **competing, "hydroxy fluoroarene": "[OH]." + _aryl_site() + "-F",
        "competing methylsulfonyl azine": _activated_ipso(*_AZINE_ACTIVATION) + "-S(=O)(=O)C",
    }
    return {**oxygen_rules,
            **{name: closure.copy() for name in _CLOSURES},
            **{name: substitution.copy() for name in _SUBSTITUTIONS}}
