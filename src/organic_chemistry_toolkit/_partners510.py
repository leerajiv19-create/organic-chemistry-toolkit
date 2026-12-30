"""Benzylic substitution and cyclocondensation from explicit halide partners."""

_BENZYL = tuple(f"oxazolidinone N-alkylation with a benzyl {label}" for label in ("bromide", "chloride"))
_FUSED = tuple(f"imidazothiazole from 2-aminothiazole and an alpha-{label} ketone"
               for label in ("bromo", "chloro"))
_REDUCE = "ionic deoxygenation of a tertiary monoaryl benzylic alcohol"
_STEPS = _BENZYL + _FUSED + (_REDUCE,)


def _families():
    center = "$(C(-c1ccccc1)(-[CX4])-[CX4])"
    yield (
        _REDUCE,
        f"[C@;H0;D4;{center}:1]-[OH;D1:2]>>[CH:1].[OH2:2]",
        f"[CH;D3;{center}:1]>>[CH0:1]-O",
        "Acid-promoted hydrosilane reduction of a tertiary benzylic alcohol, then "
        "aqueous workup. Assume hydride capture without skeletal rearrangement. "
        "Compare dehydration, rearrangement, ether cleavage and aromatic capture. "
        "Water is a formal coproduct. The planar cation does not fix the product face.",
        ("CC(C)(O)c1ccccc1",), ("CC(C)c1ccccc1", "O"),
    )
    site = "$(N1C(=O)O[CX4][CX4]1)"
    benzyl = "[CH2;D2;R0;$(C-c1ccccc1):1]"
    thiazole = "[c;R1;$(c1nccs1):1]1:[n;D2;R1:2]:[c;R1:3]:[c;R1:4]:[s;R1:5]:1"
    product = "[c:1]12:[n:2](:[c:3]:[c:4]:[s:5]:1):[cH:7]:[c:8]:[nH0:6]:2"
    for x, alkylate, close in zip(("Br", "Cl"), _BENZYL, _FUSED):
        yield (
            alkylate,
            benzyl + f"-[{x}:2].[NH;D2;+0;{site}:3]>>[CH2:1]-[NH0:3].[{x}H:2]",
            benzyl + f"-[NH0;D3;+0;{site}:3]>>[CH2:1]{x}.[NH:3]",
            "Preform the cyclic carbamate anion, then add limiting benzyl halide. "
            "Model N capture at the benzylic carbon without a metal coupling catalyst. "
            "Compare O alkylation, ring opening and competing aromatic substitution. "
            "HX represents acid captured by base.",
            (x + "Cc1ccccc1", "O=C1NCCO1"), ("O=C1OCCN1Cc1ccccc1", x),
        )
        yield (
            close,
            "[NH2;D1:6]-" + thiazole + f".[{x}:10]-[CH2;D2:7]-[C;$(C(-[#6])-[#6]):8](=[O:9])"
            + ">>" + product + f".[OH2:9].[{x}H:10]",
            product.replace("[c:8]", "[c;$(c-[#6]):8]") +
            ">>[NH2:6]-[c:1]1:[n:2]:[c:3]:[c:4]:[s:5]:1."
            + x + "[CH2:7]-[C:8]=O",
            "Heat the free aminothiazole with a primary alpha-haloketone, then neutralize. "
            "Ring nitrogen bonds to the halomethyl carbon and exocyclic N to the "
            "carbonyl carbon. Compare alternate N capture, incomplete cyclization "
            "and ester hydrolysis. HX is formal before neutralization.",
            ("Nc1nccs1", "CC(=O)C" + x), ("Cc1cn2ccsc2n1", "O", x),
        )


def _restrictions():
    common = {
        "charged atom": "[!+0]", "explicit hydrogen": "[#1]",
        "other nucleophile": "[OH,SH,nH]", "epoxide": "[O;r3]",
        "multiple leaving groups": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
        "other electrophile": "[$([C,S](=O)[F,Cl,Br,I]),$(C=C-C=O)]",
        "extra nitrogen": "[#7].[#7].[#7]",
    }
    alkylate = {**common, "additional nitrogen": "[#7].[#7]", "amine": "[NH2]",
                "halide on carbamate": "[CX4][Cl,Br,I].[NH]", "carbonyl on halide": "C=O.[Cl,Br,I]",
                "additional carbonyl": "C=O.C=O", "activated fluoride": "cF.C#N"}
    close = {**common, "other amine": "[NH]", "nitrogen on ketone": "[#7].[CX4][Cl,Br,I]",
             "aldehyde": "[CH]=O", "additional ketone": "[#6]C(=O)[#6].[#6]C(=O)[#6]",
             "ketone on aminoazole": "[NH2].[#6]C(=O)[#6]"}
    reduce = {
        "unsupported atom": "[!#6;!#8;!#9;!Cl;!Br]", "charged atom": "[!+0]",
        "extra hydroxyl": "[OH].[OH]", "additional unsaturation": "C=,#*",
        "acid-sensitive ether": "[$(C(O)O),$([O;r3]),$([O;r4]),$(OO),$(c[CH2]O)]",
        "tertiary ether": "[O;D2]-[CX4;H0]", "alkyl halide": "[CX4][Cl,Br]",
        "small ring": "[C;r3,r4]",
    }
    return {_REDUCE: reduce, **{name: alkylate.copy() for name in _BENZYL},
            **{name: close.copy() for name in _FUSED}}
