"""CDI closure of amino alcohols and acylation of NH oxazolidinones."""

_ACYL = "oxazolidinone N-acylation with an acyl chloride"
_CLOSE = {(size, kind): f"{size}-membered cyclic carbamate from a {kind} amino alcohol and CDI"
          for size in (5, 6) for kind in ("primary", "secondary")}
_STEPS = (_ACYL, *_CLOSE.values())


def _chain(size, rings):
    # Exclude hemiaminals and geminal heteroatoms without counting D as a substituent.
    return "-".join(f"[CX4;R{rings};!$(C(-[!#6;!#1])-[!#6;!#1]):{i}]"
                    for i in range(2, size - 1))


def _families():
    # Match only the NH site; neither carbon stereocenter needs a bond edit.
    ring = "$(N1-[CX4]-[CX4]-[O;D2;+0]-[C;D3;+0]-1=[O;D1;+0])"
    acyl = "[C;D3;+0;$(C-[#6]):2](=[O;D1;+0:3])"
    yield (
        _ACYL,
        acyl + f"-[Cl;D1;+0:4].[NH;D2;+0;{ring}:1]" +
        ">>[C:2](=[O:3])-[NH0:1].[ClH:4]",
        acyl + f"-!@[NH0;D3;+0;{ring}:1]>>[C:2](=[O:3])Cl.[NH:1]",
        "Preform the oxazolidinone anion with a non-nucleophilic base in dry THF at low "
        "temperature, then add the acyl chloride. Check O-acylation and epimerization. "
        "HCl represents the acid equivalent trapped by base.",
        ("CCC(=O)Cl", "O=C1N[C@H](C)CO1"), ("CCC(=O)N1[C@H](C)COC1=O", "Cl"),
    )

    im = "[n;D3;+0;$(n1[cH][nH0;D2][cH][cH]1):{}]"
    cdi = "[O;D1;+0:7]=[C;D3;+0:6](-" + im.format(8) + ")-" + im.format(9)
    for (size, kind), name in _CLOSE.items():
        primary = kind == "primary"
        # A secondary amine has a second saturated carbon substituent.
        extra = "" if primary else ";$(N(-[CX4])-[CX4])"
        free = "[NH2;D1;+0:1]" if primary else f"[NH;D2;+0{extra}:1]"
        bound = "[NH;D2;+0:1]" if primary else f"[NH0;D3;+0{extra}:1]"
        mapped = "-".join(f"[*:{i}]" for i in range(2, size - 1))
        arm = "C" * (size - 3)
        prefix = "N" if primary else "CN"
        yield (
            name,
            free + "-" + _chain(size, 0) + "-[OH;D1;+0:5]." + cdi +
            ">>" + ("[NH:1]" if primary else "[NH0:1]") + "1-" + mapped +
            "-[OH0:5]-[C:6]-1=[O:7].[nH:8].[nH:9]",
            bound + "1-" + _chain(size, 1) + "-[O;D2;+0:5]-[C;D3;+0:6]-1=[O;D1;+0:7]"
            ">>" + ("[NH2:1]" if primary else "[NH:1]") + "-" + mapped +
            "-[OH:5].[O:7]=[C:6](-n1ccnc1)-n1ccnc1",
            "Use one equivalent of carbonyldiimidazole (CDI) under dry, dilute conditions. "
            "Warm as needed for intramolecular closure of the flexible amino alcohol. "
            "Check for open intermediates and intermolecular urea formation, especially "
            "for slower six-membered closure. Both imidazoles leave.",
            (prefix + arm + "O", "O=C(n1ccnc1)n1ccnc1"),
            (prefix + "1" + arm + "OC1=O", "c1cnc[nH]1", "c1cnc[nH]1"),
        )


def _restrictions():
    common = {"charge": "[!+0]", "epoxide": "[O;r3]", "peroxide": "OO",
              "reactive sulfur": "[SH,SX2]", "alkyl halide": "[CX4][Cl,Br,I]",
              "sulfonyl halide": "S(=O)(=O)[Cl,Br,F]", "exchangeable isotope": "[#1]-[N,O,S]",
              "additional nitrogen": "N.[#7]", "additional carbonyl": "C=O.C=O"}
    closure = {**common, "additional hydroxyl": "[OH].[OH]", "carbonyl on amino alcohol": "N.C=O",
               "hindered alcohol": "[OH][CX4;H0]"}
    return {
        _ACYL: {**common, "free hydroxyl": "[OH]", "nitrogen on donor": "[#7].C(=O)Cl",
                "terminal alkyne": "[CH]#C"},
        **{name: closure.copy() for name in _CLOSE.values()},
    }
