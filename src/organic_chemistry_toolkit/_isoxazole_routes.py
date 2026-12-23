"""Net C-acylation and two competing beta-ketonitrile cyclocondensations."""

_ACETONITRILE = "ester acylation of acetonitrile"
_SUBSTITUTED = "ester acylation of a substituted acetonitrile"
_OXIME = "5-aminoisoxazole formation via ketoxime"
_AMIDOXIME = "3-aminoisoxazole formation via amidoxime"
_C4 = " (4-substituted)"
_CLOSURES = (_OXIME, _OXIME + _C4, _AMIDOXIME, _AMIDOXIME + _C4)
_ACYLATIONS = (_ACETONITRILE, _SUBSTITUTED)
_STEPS = (*_ACYLATIONS, *_CLOSURES)


def _families():
    # 1/2 = ester carbonyl, 3 = nitrile alpha carbon, 4/5 = CN.
    # Require a remaining alpha H for product deprotonation and aromatization.
    acyl = "[C;X3;H0;+0;$(C-[#6]):1](=[O;D1;+0:2])"
    ester = acyl + "-!@[O;D2;+0:6]-[C;X4;+0;$([CH3]),$([CH2]-[#6]):7]"
    cyano = "[C;X2;+0:4]#[N;D1;+0:5]"
    for name, h, donor, product in (
        (_ACETONITRILE, 3, "CC#N", "CC(=O)CC#N"),
        (_SUBSTITUTED, 2, "CCC#N", "CC(=O)C(C)C#N"),
    ):
        carbon = ";$(C(-[#6])-[C]#N)" if h == 2 else ""
        alpha = f"[CH{h};D{4-h};X4;+0{carbon}:3]"
        keto = _ketonitrile(h - 1)
        yield (
            name,
            ester + "." + alpha + "-" + cyano +
            f">>[C:1](=[O:2])-[CH{h-1}:3]-[C:4]#[N:5].[OH:6]-[C:7]",
            keto + f">>[C:1](=[O:2])OC.[CH{h}:3]-[C:4]#[N:5]",
            "Preform the nitrile alpha anion with LDA in cold dry THF, then add "
            "limiting ester. C-attack and alkoxide loss; acid workup gives the keto "
            "form and alcohol. Check ester enolization, self-condensation and further "
            "acylation. No alpha configuration assigned. Reverse proposes a methyl ester.",
            ("COC(C)=O", donor), (product, "CO"),
        )

    # 6/7 now denote hydroxylamine N/O. In either orientation the nitrile N
    # becomes NH2. Only the former ketone oxygen is discarded as water.
    hydroxylamine = "[NH2;D1;+0:6]-[OH;D1;+0:7]"
    # Explicit H counts also handle bracketed isotope labels at C4.
    for name, bridge, path, example, substituted in (
        (_OXIME, "[oH0:7]:[nH0:6]",
         "Ketone condensation gives an oxime; oxime O closes onto the nitrile, "
         "then proton transfer gives the 5-amino ring.",
         "Cc1cc(N)on1", "Cc1c(C)c(N)on1"),
        (_AMIDOXIME, "[nH0:6]:[oH0:7]",
         "N-addition to the nitrile gives an amidoxime; O closes onto the ketone "
         "and dehydration gives the 3-amino ring.",
         "Cc1cc(N)no1", "Cc1c(C)c(N)no1"),
    ):
        for h, suffix, middle, ketone, target in (
            (2, "", "[cH;D2;+0:3]", "CC(=O)CC#N", example),
            (1, _C4, "[c;D3;+0;$(c-!@[#6]):3]", "CC(=O)C(C)C#N", substituted),
        ):
            ring = f"[c:1]1:[cH{h-1}:3]:[c:4](-[NH2:5]):" + bridge + ":1"
            query = "[o;D2;+0:7]:[n;D2;+0:6]" if name == _OXIME else "[n;D2;+0:6]:[o;D2;+0:7]"
            reverse = ("[c;D3;+0;$(c-!@[#6]):1]1:" + middle +
                       ":[c;D3;+0:4](-[NH2;D1;+0:5]):" + query + ":1")
            yield (
                name + suffix,
                _ketonitrile(h) + "." + hydroxylamine + ">>" + ring + ".[OH2:2]",
                reverse + f">>[C:1](=O)-[CH{h}:3]-[C:4]#[NH0:5].[NH2:6]-[OH:7]",
                "Free hydroxylamine, aqueous alcohol and warming; net candidate. " + path +
                " Nitrile N becomes amino N. Compare both orientations and incomplete "
                "condensation; pH and substrate matter. No regioselectivity assigned.",
                (ketone, "NO"), (target, "O"),
            )


def _ketonitrile(h):
    carbon = ";$(C([#6])([#6])[#6])" if h == 1 else ""
    return ("[C;X3;H0;+0;$(C([#6])[#6]):1](=[O;D1;+0:2])-!@"
            f"[CH{h};D{4-h};X4;+0{carbon}:3]-[C;X2;+0:4]#[N;D1;+0:5]")


def _restrictions():
    common = {
        "additional carbonyl": "C=O.C=O",
        "multiple nitriles": "C#N.C#N",
        "alkyl halide": "[CX4][Cl,Br,I]",
        "Michael acceptor": "C=C-C=O",
    }
    base = {
        **common,
        "protic site": "[OH,NH,NH2,SH,nH]",
        "terminal alkyne": "[CH]#C",
        "carbonyl on nitrile partner": "C#N.C=O",
        "epoxide": "C1CO1",
    }
    return {_ACETONITRILE: base.copy(), _SUBSTITUTED: base,
            **{name: common.copy() for name in _CLOSURES}}
