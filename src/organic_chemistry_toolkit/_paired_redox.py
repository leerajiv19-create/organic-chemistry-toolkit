"""Two-site net redox on one connected molecule; no selective stopping."""

# Explicit two-site extent is distinct from the planner's single-site
# "NaBH4 ..." and "PCC ..." reagent prediction profiles.
_REDUCE = "dialdehyde reduction with excess NaBH4"
_OXIDIZE = "double primary alcohol oxidation with PCC"
_STEPS = (_REDUCE, _OXIDIZE)


def _edit(reduce):
    def site(i):
        substrate = ("[CH;X3;+0;$(C-[#6]):%d]=[O;X1;+0:%d]" if reduce else
                     "[CH2;X4;+0;$(C-[#6]):%d]-[OH;X2;+0:%d]")
        product = "[CH2:%d]-[OH:%d]" if reduce else "[CH:%d]=[OH0:%d]"
        return substrate % (i, i+1), product % (i, i+1)
    return ">>".join(f"({a}.{b})" for a, b in zip(site(1), site(3)))


def _families():
    dial, diol = ("O=CCCCC=O",), ("OCCCCCO",)
    yield (_REDUCE, _edit(True), _edit(False),
           "Excess NaBH4, then aqueous workup. Reduce both aldehydes to primary alcohols.",
           dial, diol)
    yield (_OXIDIZE, _edit(False), _edit(True),
           "Sufficient PCC under dry conditions for both primary alcohols. "
           "Net dialdehyde before hydration or cyclization.", diol, dial)


def _restrictions():
    common = {
        "free acid": "[C,S,P](=O)[OH]",
        "acid halide": "C(=O)[Cl,Br,I,F]",
        "anhydride": "C(=O)OC(=O)",
        "peroxide": "OO",
        "free amine": "[NX3;!$(NC=O);!$(NS=O)]",
        "thiol": "[SH]",
    }
    return {
        _REDUCE: {**common, "additional aldehyde": "[CH]=O.[CH]=O.[CH]=O",
                  "ketone": "[#6]C(=O)[#6]", "imine": "C=N", "conjugated enal": "C=C[CH]=O"},
        _OXIDIZE: {**common, "additional primary alcohol": "[CH2][OH].[CH2][OH].[CH2][OH]",
                   "secondary alcohol": "[CH;X4][OH]", "phenol": "c[OH]",
                   "sulfide": "[SX2]", "vicinal diol": "[OH]CC[OH]"},
    }
