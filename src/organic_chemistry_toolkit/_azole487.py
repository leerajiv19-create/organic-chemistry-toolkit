"""Acidic cleavage at a drawn pyrrolic azole N; no tautomer normalization."""

_THP, _BOC, _PMB = _STEPS = tuple(
    f"azole N-{group} deprotection" for group in ("THP", "Boc", "PMB")
)

# Require another ring nitrogen in the same aromatic five-membered ring.
_SITE = ("n;+0;R1;!$(n1nnnn1);"
         "$(n1:n:[c,n]:[c,n]:[c,n]:1),$(n1:c:n:[c,n]:c:1)")
_FREE = f"[{_SITE};D2;H1:1]"
_BOUND = f"[{_SITE};D3;H0:1]-!@"


def _families():
    note = (" Show the neutral N-H at the original attachment site after workup; "
            "tautomer populations and regioisomer preferences are unresolved.")
    yield (
        _THP,
        _BOUND + "[CH;D3;+0:2]1-[CH2;D2:3]-[CH2;D2:4]-[CH2;D2:5]-[CH2;D2:6]-[O;D2;+0:7]-1"
        ">>[nH:1].O=[CH:2][CH2:3][CH2:4][CH2:5][CH2:6][OH:7]",
        _FREE + ">>[nH0:1]-C1CCCCO1",
        "Dilute aqueous acid. Show 5-hydroxypentanal in its open form (hemiacetal "
        "equilibrium), with carbonyl oxygen supplied by water." + note,
        ("Cc1ccn(C2CCCCO2)n1",), ("Cc1cc[nH]n1", "O=CCCCCO"),
    )
    # Do not choose which methyl eliminates when they are isotope-distinguished.
    yield (
        _BOC,
        _BOUND + "[C;D3:2](=[O;D1:3])-[O;D2:4]-[C;D4:5](-[0CH3;D1:6])(-[0CH3;D1:7])-[0CH3;D1:8]"
        ">>[nH:1].[O:3]=[C:2]=[O:4].[CH2:6]=[C:5]([CH3:7])[CH3:8]",
        _FREE + ">>[nH0:1]-C(=O)OC(C)(C)C",
        "TFA in dichloromethane, then neutralize. Model decarboxylation and "
        "isobutene loss; tert-butyl trapping can compete." + note,
        ("CC(C)(C)OC(=O)n1ncc2ccccc21",), ("[nH]1ncc2ccccc21", "O=C=O", "C=C(C)C"),
    )
    ring = "[c:3]1:[cH:4]:[cH:5]:[c:6](-[O:7]-[CH3:8]):[cH:9]:[cH:10]:1"
    yield (
        _PMB,
        _BOUND + "[CH2;D2:2]-" + ring + ">>[nH:1].O-[CH2:2]-" + ring,
        _FREE + ">>[nH0:1]-Cc1ccc(OC)cc1",
        "Strong aqueous TFA, warm if needed. Conditional on acidolysis and water "
        "capture of the para-methoxybenzyl fragment as anisyl alcohol; check incomplete "
        "cleavage, retrapping and acid sensitivity." + note,
        ("COc1ccc(Cn2cncc2)cc1",), ("[nH]1cncc1", "COc1ccc(CO)cc1"),
    )


def _restrictions():
    common = {
        "charge outside nitro": "[!+0;!$([N+](=O)[O-]);!$([O-][N+]=O)]",
        "acetal or ketal": "[CX4](-O)-O",
        "silyl ether": "[Si]-O",
        "epoxide, aziridine or thiirane": "[O,N,S;r3]",
        "enol ether or enamine": "C=C-[O,N]",
        "aminal": "[CX4](-[N,n])-[N,n]",
        "N- or S-trityl group": "[N,n,S]-C(-c)(-c)-c",
        "anhydride": "C(=O)OC(=O)",
        "imine": "[CX3]=[NX2]",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
        "organometallic": "[#6]-[Li,Mg,Zn]",
    }
    sensitive = {
        _THP: ("N,O-acetal", "[CX4](-O)-[N,n]"),
        _BOC: ("tert-alkyl ether, ester or alcohol", "O-[CX4](-[#6])(-[#6])-[#6]"),
        _PMB: ("PMB group", "[N,n,O,S]-[CH2]-c1ccc(OC)cc1"),
    }
    return {
        name: {**common, **{f"competing {label}": pattern if other != name else f"{pattern}.{pattern}"
                            for other, (label, pattern) in sensitive.items()}}
        for name in _STEPS
    }
