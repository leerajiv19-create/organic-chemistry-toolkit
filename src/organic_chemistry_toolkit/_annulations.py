"""Net five-membered closures of a halo electrophile and a second pi acceptor."""

_ARYL = ("F", "Cl", "Br")
_ALKYL = ("Cl", "Br", "I")
_IND = tuple(f"hydrazine annulation of ortho {x} aryl nitrile ({h}H)"
             for x in _ARYL for h in (1, 2))
_IM = tuple(f"aminoazine annulation of alpha {x} carbonyl ({kind})"
            for x in _ALKYL for kind in ("primary", "secondary"))
_STEPS = _IND + _IM

# 1 loses X (3) to N5; N6 captures the pi acceptor C2. The fifth atom
# (7) lies between the electrophiles or between the nucleophiles.
_CN = "[c,n;+0;H0,H1]"
_EDGE = f"$([c,n]1:c:{_CN}:{_CN}:{_CN}:{_CN}:1)"


def _closure(x, electrophile, donor, ring, cut, *, alpha_h=None):
    """Join 1–5 and 6–2; place the conserved bridge on the three-atom partner."""
    nitrile = alpha_h is None

    def cycle(atoms):
        a, b, n, terminal, bridge = atoms
        middle = (terminal, b, bridge) if nitrile else (bridge, terminal, b)
        return ":".join((a + "1", n, *middle)) + ":1"

    if nitrile:
        feeds = f"[NH0:4]#[C:2]-[c:7]:[c:1]{x}.[NH2:5]-[NH2:6]"
        coproduct = ""
    else:
        feeds = f"O=[C:2]-[CH{alpha_h}:1]{x}.[nH0:5]:[c:7]-[NH2:6]"
        coproduct = ".[OH2:4]"
    forward = (electrophile + f"-[{x};D1;+0:3]." + donor +
               ">>" + cycle(ring) + ".[*H:3]" + coproduct)
    return forward, cycle(cut) + ">>" + feeds


def _families():
    for i, name in enumerate(_IND):
        x = _ARYL[i // 2]
        h = i % 2
        # Ortho CN activates the ipso carbon. Preserve the nitrile N as NH2;
        # both ring N atoms are hydrazine-derived, including either isotope order.
        forward, reverse = _closure(
            x, "[N;D1;+0:4]#[C;D2;+0:2]-!@[c;R1;+0:7]:"
            f"[c;R1;+0;{_EDGE}:1]", "[NH2;D1;+0:5]-[NH2;D1;+0:6]",
            ("[c:1]", "[c:2](-[NH2:4])", f"[nH{1-h}:5]", f"[nH{h}:6]", "[c:7]"),
            (f"[c;R2;+0;{_EDGE}:1]", "[c;R1;+0:2](-[NH2;D1;+0:4])",
             f"[nH{1-h};D2;+0:5]", f"[nH{h};D2;+0:6]", "[c;R2;+0:7]"))
        yield (
            name, forward, reverse,
            "Free hydrazine, heated alcoholic medium. Net aromatic substitution "
            "and nitrile capture with proton transfers; HX before neutralization. "
            "Compare incomplete substitution, amidrazone formation and other sites. "
            "1H and 2H are unranked tautomers, not distinct regioselectivity claims.",
            ("N#Cc1ccccc1" + x, "NN"),
            ("Nc1[nH]nc2ccccc12" if h else "Nc1n[nH]c2ccccc12", x),
        )

    for i, name in enumerate(_IM):
        x = _ALKYL[i // 2]
        h = 1 - i % 2
        # H or C on the carbonyl; CH2X or CH(R)X at alpha. Consuming
        # the alpha H aromatizes the ring and erases any local chirality.
        alpha = "H2;D2" if h else "H1;D3;$(C(-[#6])-[#6])"
        formed = "H1;D2" if h else "H0;D3;$(c-!@[#6])"
        forward, reverse = _closure(
            x, "[O;D1;+0:4]=[C;X3;+0;H1,$(C(-[#6])-[#6]):2]-!@"
            f"[CX4;!R;+0;{alpha}:1]",
            f"[nH0;D2;R1;+0;{_EDGE}:5]:[c;R1;+0:7]-[NH2;D1;+0:6]",
            (f"[cH{h}:1]", "[c:2]", "[nH0:5]", "[nH0:6]", "[c:7]"),
            (f"[c;R1;+0;{formed}:1]", "[c;R1;+0;H1,$(c-!@[#6]):2]",
             f"[nH0;D3;R2;+0;{_EDGE}:5]", "[nH0;D2;R1;+0:6]", "[c;R2;+0:7]"),
            alpha_h=h + 1)
        yield (
            name, forward, reverse,
            "Free adjacent aminoazine, warm ethanol then neutralization. Ring N "
            "alkylation and amino condensation give formal HX and water. Compare "
            "other ring N sites, exocyclic alkylation and elimination, especially "
            "for secondary halides. No preference; reverse omits alpha stereochemistry.",
            ("CC(=O)" + ("C" if h else "C(C)") + x, "Nc1ccccn1"),
            ("Cc1cn2ccccc2n1" if h else "Cc1c(C)n2ccccc2n1", x, "O"),
        )


def _restrictions():
    common = {
        "epoxide": "C1CO1",
        "sulfonyl halide": "S(=O)(=O)[F,Cl,Br]",
        "free thiol": "[SH,S-]",
        "free alkylamine": "[CX4][NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
    }
    ind = {**common, "competing carbonyl": "C=O", "alkyl halide": "[CX4][Cl,Br,I]"}
    im = {**common, "additional carbonyl": "C=O.C=O",
          "additional alkyl halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
          "additional aryl amine": "c[NH2].c[NH2]"}
    return {**{name: ind.copy() for name in _IND},
            **{name: im.copy() for name in _IM}}
