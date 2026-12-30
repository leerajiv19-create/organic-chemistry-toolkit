"""Net aryl transfer to indoles and ambident six-membered lactams."""

_HALIDES = (("bromide", "Br"), ("iodide", "I"))
_INDOLE = tuple(f"indole N-coupling with aryl {label}" for label, _ in _HALIDES)
_SITES = tuple(f"2-pyridone or pyridazinone {site}-coupling with aryl {label}"
               for label, _ in _HALIDES for site in ("N", "O"))
_OTHER_SITE = {name: _SITES[i ^ 1] for i, name in enumerate(_SITES)}
_STEPS = (*_INDOLE, *_SITES)


def _families():
    # Each cut restores only a non-ring bond to an explicit aryl halide.
    ipso = "[c;D3;+0;r6:1]"
    # The two pyrrolic carbons must not form a second fused benzene
    # ring. Carbazoles have their own donor and compatibility rules.
    indole = "$(n1[c;R1][c;R1]c2ccccc12)"
    # Constrain both sides of the carbonyl. The optional extra N must
    # be adjacent to the lactam N, not beside the carbonyl carbon.
    center = "[c;R1;+0;$(c1:n:[c,nH0]:c:c:c:1):4]"
    lactam = "[O;D1;+0:3]=" + center + ":[nH;D2;R1;+0:5]"
    for i, (label, x) in enumerate(_HALIDES):
        feed = ipso + f"-[{x};D1;+0:2]."
        release = f".[{x}H:2]"
        conditions = (
            "Screen ligated Cu(I) with carbonate in dry polar solvent and heat. "
            "Net coupling only; HX represents acid before base capture. Check "
            "dehalogenation, competing substitution, ester stability and binding "
            "by basic nitrogen sites. "
        )
        yield (
            _INDOLE[i],
            feed + f"[nH;D2;+0;{indole}:3]>>[c:1]-[nH0:3]" + release,
            ipso + f"-!@[nH0;D3;+0;{indole}:3]>>[c:1]{x}.[nH:3]",
            conditions + "Compare C-arylation of the indole, especially with a free C3.",
            (x + "c1ccccc1", "c1ccc2[nH]ccc2c1"), ("c1ccc(-n2ccc3ccccc32)cc1", x),
        )
        for name, product, cut, example in (
            (_SITES[2*i], "[nH0:5]:[c:4]=[O:3]",
             "[nH0;D3;R1;+0:5]:" + center + "=[O;D1;+0:3]", "O=c1ccccn1-c1ccccc1"),
            (_SITES[2*i+1], "[O:3]-[c:4]:[nH0:5]",
             "[O;D2;+0:3]-" + center + ":[nH0;D2;R1;+0:5]", "c1ccc(Oc2ccccn2)cc1"),
        ):
            yield (
                name, feed + lactam + ">>[c:1]-" + product + release,
                ipso + "-!@" + cut + f">>[c:1]{x}.[O:3]=[c:4]:[nH:5]",
                conditions + "The drawn lactam gives an ambident anion. Compare N and "
                "O transfer; ligand and counterion can affect the site. No preference assigned.",
                (x + "c1ccccc1", "O=c1cccc[nH]1"), (example, x),
            )


def _restrictions():
    return {name: {
        "other protic group": "[O,S,N;!H0]", "multiple NH": "[nH].[nH]",
        "charged atom": "[!+0]", "additional halide": "c[Br,I].c[Br,I]",
        "halide on NH substrate": "[nH].c[Br,I]", "other bromide or iodide": "[Br,I]-[!c]",
        "alkyl chloride": "[CX4]Cl", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
        "other coupling partner": "[#5,#50]", "terminal alkyne": "[CH]#C",
        "epoxide": "[O;r3]", "Michael acceptor": "C=C-C=O", "aldehyde": "[CH]=O",
    } for name in _STEPS}
