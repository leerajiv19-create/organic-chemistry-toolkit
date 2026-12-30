"""Compare both alkoxide closures of a vicinal diol on a haloacetamide."""

_STEPS = tuple(f"vicinal diol cyclization of a {x}acetamide" for x in ("chloro", "bromo"))


def _families():
    for name, x in zip(_STEPS, ("Cl", "Br")):
        # Recursive queries anchor either OH to the same short tether.
        tether = f"[CH2][NH]C(=O)[CH2]{x}"
        oxygen = f"[OH;$(O[CH]([CH2][OH]){tether}),$(O[CH2][CH]([OH]){tether}):1]"
        site = "[CH2;$(C-C(=O)N):2]"
        closed = "[O;$(O1[CH]([CH2][OH])[CH2][NH]C(=O)[CH2]1),$(O1[CH2][CH]([OH])[CH2][NH]C(=O)[CH2]1):1]"
        yield (
            name, f"({oxygen}.{site}-[{x}:3])>>[OH0:1]-[CH2:2].[*H:3]",
            closed + "-" + site + ">>([OH:1].[CH2:2]" + x + ")",
            "Base under dilute conditions. Compare attack at the primary haloacetamide "
            "carbon by either alkoxide. Six- and seven-membered closures retain the "
            "original alcohol center. Check competing amide deprotonation and "
            "intermolecular reaction. HX is formal; no ring-size preference assigned.",
            ("O=C(C" + x + ")NCC(O)CO",), ("O=C1COC(CO)CN1", x),
        )


def _restrictions():
    return {name: {"charged atom": "[!+0]", "explicit hydrogen": "[#1]",
                   "additional halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
                   "additional OH": "[OH].[OH].[OH]", "extra nitrogen": "[#7].[#7]"}
            for name in _STEPS}
