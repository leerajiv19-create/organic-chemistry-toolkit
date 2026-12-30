"""Electrophilic halogen transfer from an intact N-halosuccinimide."""

_HALOGENS = (("Cl", "chlorination", "NCS"), ("Br", "bromination", "NBS"),
             ("I", "iodination", "NIS"))
_STEPS = tuple(f"activated benzene ring {kind} with {donor}"
               for _, kind, donor in _HALOGENS)


def _families():
    # Ortho and para C-H to an O or N donor on a carbocyclic six-ring.
    # Include amides and carbamates but not nitro, imide or ammonium N.
    donor = "[$([OH]),$(O-[CX4,c]),$([NX3;+0;!$(N-[!#6]);!$(N(C=O)C=O)])]"
    site = f";+0;$(c1ccccc1-{donor}),$(c1ccc(-{donor})cc1):1]"
    for name, (x, _, reagent) in zip(_STEPS, _HALOGENS):
        yield (
            name,
            "[cH" + site + ".[N;D3;+0;$(N1C(=O)[CH2][CH2]C1=O):2]-[" + x + ";D1;+0:3]"
            ">>[cH0:1]-[" + x + ":3].[NH:2]",
            "[cH0" + site + "-[" + x + ";D1;+0:3]>>[cH:1].[" + x + ":3]N1C(=O)CCC1=O",
            f"Limiting {reagent} under polar electrophilic conditions without light or "
            "radical initiation. Compare open ortho and para sites for each donor. "
            "Check N- or O-halogenation, protonation, further substitution and ring "
            "deactivation. Benzylic radical substitution requires different conditions. "
            "No product ratio assigned.",
            ("COc1ccccc1", "O=C1CCC(=O)N1" + x),
            ("COc1ccc(" + x + ")cc1", "O=C1CCC(=O)N1"),
        )


def _restrictions():
    return {name: {
        "charged partner": "[!+0]", "explicit hydrogen": "[#1]",
        "other oxidizable function": "[$(C=C),$(C#C),$([CH]=O),$(OO),SX2,SH]",
        "other reactive ring": "[nH,o,s,$(n1cccc1)]",
        "aliphatic amine": "[NX3;!$(Nc);!$(NC=O)]",
        "activated acyl group": "[C,S](=O)[Cl,Br,I,F]",
        "activated methylene": "[CH2]([C]~[N,O])-[C]~[N,O]",
    } for name in _STEPS}
