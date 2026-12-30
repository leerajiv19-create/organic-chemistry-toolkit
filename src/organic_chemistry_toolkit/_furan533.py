"""Sequential alpha metalation, benzyl capture and independent furan bromination."""

_METALATE = "furan alpha lithiation"
_BENZYL = "organolithium benzylation of 2-furyllithium"
_BROMINE = "furan ring bromination with molecular bromine"
_STEPS = (_METALATE, _BENZYL, _BROMINE)


def _families():
    # Three remaining C-H sites constrain the metalation to parent furan.
    alpha = ";R1;+0;$(c1[cH][cH][cH]o1):1]"
    lithio = "[cH0" + alpha + "-[Li;D1;+0"
    yield (
        _METALATE, "[cH" + alpha + ">>[cH0:1]-[Li]",
        lithio + "]>>[cH:1]",
        "Metalate furan first with n-BuLi in dry THF, without the electrophile. "
        "Use the 2-furyllithium in situ before workup. The C-Li bond is formal; "
        "butane from the external base is omitted. Check ring opening.",
        ("c1ccoc1",), ("[Li]c1ccco1",),
    )
    benzyl = "[CH2;D2;+0;R0;$(C-c1ccccc1):3]"
    yield (
        _BENZYL, lithio + ":2]." + benzyl + "-[Br;D1;+0:4]"
        ">>[cH0:1]-[CH2:3].[Li:2]-[Br:4]",
        "[cH0" + alpha + "-!@" + benzyl + ">>[cH0:1]-[Li].[CH2:3]Br",
        "Add primary benzyl bromide to preformed 2-furyllithium in dry THF. "
        "Quench residual organolithium and isolate the benzylfuran before "
        "further reaction. Check halogen exchange and homocoupling. Formal LiBr.",
        ("[Li]c1ccco1", "BrCc1ccccc1"), ("c1ccc(Cc2ccco2)cc1", "[Li]Br"),
    )
    site = ";R1;+0;$(c1ccco1),$(c1ccoc1):1]"
    yield (
        _BROMINE, "[cH" + site + ".[Br;D1;+0:2]-[Br;D1;+0:3]"
        ">>[cH0:1]-[Br:2].[BrH:3]",
        "[cH0" + site + "-[Br:2]>>[cH:1].[Br:2]Br",
        "Limiting Br2 in DMF without Lewis acid or radical initiation. "
        "Net ring substitution, HBr before neutralization. Compare available "
        "ring positions, addition, ring opening and further bromination. "
        "Benzylic bromination can compete. No site ratio assigned.",
        ("Cc1ccco1", "BrBr"), ("Cc1ccc(Br)o1", "Br"),
    )


def _restrictions():
    return {
        _BENZYL: {
            "incompatible functionality": "[!#6;!#9;!#17;!#35;!#3;!o]",
            "additional bromide": "Br.Br", "aryl bromide": "cBr",
            "alkyl chloride": "[CX4]Cl", "charge": "[!+0]",
            "additional organolithium": "[Li].[Li]", "unsaturation": "C=,#C",
            "electrophile on organolithium": "[Li].Br", "additional furan": "o.Br",
        },
        _BROMINE: {
            "incompatible functionality": "[!#6;!#9;!#17;!#35;!o]",
            "charge": "[!+0]", "multiple furans": "o.o",
            "competing unsaturation": "C=,#C", "alkyl halide": "[CX4][Br,Cl]",
            "fused furan": "[$(o1[c;R2]ccc1),$(o1c[c;R2]cc1)]",
        },
    }
