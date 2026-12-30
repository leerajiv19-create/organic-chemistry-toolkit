"""Thiolate displacement of alkyl sulfonates."""

from ._primary_transfer import _GROUPS

_SULFONATES = _GROUPS[3:]
_STEPS = tuple(f"{group} displacement with a thiol" for group, *_ in _SULFONATES)

# Require open flanks for cyclic secondary sites. A remote ring oxygen is
# allowed, but not an anomeric center, ring junction or adjacent branch.
_SITE = ("[C@;X4;+0;H3,$([CH2]-[#6]),"
         "$([CH;R1;r5,r6,r7](-@[CH2;R1])-@[CH2;R1]);"
         "!$(C-[CX4]([#6])([#6])[#6]):1]")


def _families():
    donor = "-[CX4,c;+0:4]"
    for name, (_, tail, leaving) in zip(_STEPS, _SULFONATES):
        yield (
            name,
            _SITE + f"-!@[{leaving};D2;H0;+0:2].[SH;D1;+0:3]" + donor +
            ">>[C@@:1]-[SH0:3]-[*:4].[OH:2]",
            _SITE + "-!@[S;D2;X2;+0:3]" + donor +
            ">>[C@@:1]" + tail + ".[SH:3]-[*:4]",
            "Generate thiolate with base in dry polar aprotic solvent, then add limiting "
            "methyl, primary or accessible cyclic secondary sulfonate. SN2 attack inverts "
            "the reacting carbon. Check backside access, elimination, thiol oxidation and "
            "further alkylation. Sulfonic acid denotes the acid equivalent captured by base.",
            ("O2C[C@H](" + tail + ")CCC2", "CCS"), ("O2C[C@@H](SCC)CCC2", tail),
        )


def _restrictions():
    from . import _primary_transfer

    common = _primary_transfer._restrictions()[_primary_transfer._S[0]]
    return {name: {**common, "alkyl halide": "[CX4][Cl,Br,I]",
                   "disulfide": "SS", "peroxide": "OO", "aldehyde": "[CH]=O"}
            for name in _STEPS}
