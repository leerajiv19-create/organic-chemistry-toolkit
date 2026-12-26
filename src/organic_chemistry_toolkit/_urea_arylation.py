"""Net N/O substitution of activated haloazines by benzimidazolinones."""

_HALIDES = (("Cl", "chloro"), ("F", "fluoro"))
_STEPS = tuple(f"benzimidazolinone {site}-arylation with activated {prefix}azine"
               for _, prefix in _HALIDES for site in ("N", "O"))
_OTHER_SITE = {name: _STEPS[i ^ 1] for i, name in enumerate(_STEPS)}


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    ipso = _activated_ipso(*_AZINE_ACTIVATION)
    # Anchor the retained substituent on the spectator nitrogen even in
    # the reverse N cut, where both nitrogens are now substituted.
    spectator = "[nH0;D3;R1;+0;$(n1(-[CX4,c])c2ccccc2nc1):6]"
    center = "[c;r5;R1;+0:4](:" + spectator + ")"
    urea = "[O;D1;+0:3]=" + center + ":[nH;D2;R1;+0:5]"
    restore = "[O:3]=[c:4](:[n:6]):[nH:5]"
    names = iter(_STEPS)
    for halogen, _ in _HALIDES:
        partner = ipso + f"-[{halogen};D1;+0:2]"
        for product, cut, example in (
            ("[nH0:5]:[c:4](:[n:6])=[O:3]",
             "[nH0;D3;R1;+0:5]:" + center + "=[O;D1;+0:3]",
             "Cn1c(=O)n(-c2ccncc2)c2ccccc21"),
            ("[O:3]-[c:4](:[n:6]):[nH0:5]",
             "[O;D2;+0:3]-" + center + ":[nH0;D2;R1;+0:5]",
             "Cn1c(Oc2ccncc2)nc2ccccc21"),
        ):
            yield (
                next(names),
                partner + "." + urea + ">>[c:1]-" + product + ".[*H:2]",
                ipso + "-!@" + cut + f">>[c:1]{halogen}." + restore,
                "Assume base in dry polar aprotic solvent and one equivalent of haloazine. "
                "Deprotonate the cyclic urea NH. Net SNAr at the activated ipso carbon "
                "through N retains the carbonyl; O capture of the delocalized anion gives "
                "a 2-aryloxybenzimidazole. Compare sites and further substitution without "
                "preference. HX denotes acid trapped by base.",
                (halogen + "c1ccncc1", "Cn1c(=O)[nH]c2ccccc21"), (example, halogen),
            )


def _restrictions():
    from ._advanced_families import _activated_ipso, _AZINE_ACTIVATION

    ipso = _activated_ipso(*_AZINE_ACTIVATION)
    blocked = {
        "other protic group": "[O,N,S;!H0]",
        "additional aromatic NH": "[nH].[nH]",
        "charged site other than nitro": "[$([!+0]);!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "alkyl halide": "[CX4]-[Cl,Br,I]",
        "alkyl sulfonate": "[CX4]-OS(=O)(=O)[#6]",
        "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "epoxide": "[O;r3]",
        "Michael acceptor": "C=C-C=O",
        "NH on activated haloazine": "[nH]." + ipso + "-[F,Cl,Br,I]",
    }
    rules = {}
    for i, (halogen, _) in enumerate(_HALIDES):
        others = ",".join(x for x in ("F", "Cl", "Br", "I") if x != halogen)
        for name in _STEPS[2*i:2*i+2]:
            rules[name] = {**blocked, "competing activated halide": ipso + f"-[{others}]"}
    return rules
