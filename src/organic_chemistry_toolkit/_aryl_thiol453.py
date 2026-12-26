"""Single thiolate displacement on cyano- or nitro-activated benzenes."""

from ._azine_routes import _HALIDES


_STEPS = tuple(f"activated {prefix}benzene substitution with a thiol"
               for _, prefix in _HALIDES)


def _site():
    from ._advanced_families import _activated_ipso, _STRONG_ACCEPTOR

    # Both the ipso carbon and the direct acceptor must be on this benzene.
    return _activated_ipso(f"c1ccccc1-{_STRONG_ACCEPTOR}", f"c1ccc(-{_STRONG_ACCEPTOR})cc1")


def _families():
    site = _site()
    for name, (x, _) in zip(_STEPS, _HALIDES):
        yield (
            name,
            site + f"-[{x};D1;+0:2].[SH;D1;+0:3]-[CX4,c;+0:4]"
            ">>[c:1]-[SH0:3]-[*:4].[*H:2]",
            site + f"-!@[S;D2;X2;+0:3]-[CX4,c;+0:4]>>[c:1]{x}.[SH:3]-[*:4]",
            "One equivalent of thiol with carbonate in polar aprotic solvent. "
            "Net thiolate SNAr ortho or para to cyano or nitro on benzene. "
            "HX denotes formal acid before base capture. Compare activated sites, "
            "further substitution and disulfide formation; no preference assigned.",
            (x + "c1ccc(C#N)cc1", "CCS"), ("CCSc1ccc(C#N)cc1", x),
        )


def _restrictions():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    site = _site()
    blocked = {
        "multiple thiols": "[SH].[SH]",
        "thiol on activated aryl halide": "[SH]." + site + "-[F,Cl,Br,I]",
        "activated azine halide": _activated_ipso(*_AZINE_ACTIVATION) + "-[F,Cl,Br,I]",
        "free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
        "aromatic NH": "[nH]",
        "phenol or free acid": "[c,$([C,S,P]=O)]-[OH]",
        "charged site other than nitro": "[$([!+0]);!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "alkyl sulfonate": "[CX4]-OS(=O)(=O)[#6]",
        "epoxide": "[O;r3]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "Michael acceptor": "C=C-[$(C=O),$(C#N),$(S(=O)=O)]",
        "disulfide": "SS",
    }
    # Different leaving groups require separate inverse rules. Avoid a
    # misleading single-site replay when another rule could also react.
    rules = {}
    for name, (x, _) in zip(_STEPS, _HALIDES):
        others = ",".join(y for y in ("F", "Cl", "Br", "I") if y != x)
        rules[name] = {**blocked, "competing activated halide": site + f"-[{others}]"}
    return rules
