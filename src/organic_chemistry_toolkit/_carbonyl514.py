"""Mapped formamide reductions, short tether condensations and benzofurans."""

_FORMAMIDE = "LiAlH4 reduction of an N-alkylformamide"
_IMINES = tuple(f"{size}-membered ketimine from a free amino ketone" for size in (5, 6))
_FURANS = tuple(f"benzofuran from salicylaldehyde and an alpha-{x} ketone" for x in ("chloro", "bromo"))
_STEPS = (_FORMAMIDE, *_IMINES, *_FURANS)


def _families():
    yield (
        _FORMAMIDE,
        "[CH;D2;+0:1](=O)-[NX3;+0;$(N-[CX4]);!$(N-[!#6]);!$(N-c):2]>>[CH3:1]-[N:2]",
        "[CH3;D1;+0:1]-[NX3;+0;H0,H1;!$(N-[!#6]);!$(N-[CX2,CX3,c]):2]>>[CH:1](=O)-[N:2]",
        "Excess LiAlH4 in dry ether, then aqueous workup. The formyl carbon "
        "becomes an N-methyl group. Oxygen enters omitted aluminium salts. "
        "Allow for N-H consumption and coordination by basic heterocycles.",
        ("CCNC=O",), ("CCNC",),
    )
    for size, name in enumerate(_IMINES, 5):
        chain = "".join(f"-[CX4;H1,H2;!R:{i}]" for i in range(4, size + 2))
        closed = "".join(f"-[CX4;H1,H2;R1:{i}]" for i in range(4, size + 2))
        retained = "".join(f"-[C:{i}]" for i in range(4, size + 2))
        yield (
            name,
            "[NH2;D1;+0:1]" + chain + "-[C;!R;$(C(-[#6])-[#6]):2]=[O:3]"
            ">>[NH0:1]1" + retained + "-[C:2]=1.[OH2:3]",
            "[N;D2;R1:1]1" + closed + "-[C;R1;$(C(-[#6])-[#6]):2]=1"
            ">>[NH2:1]" + retained + "-[C:2]=O",
            "Start with the free amine, then use catalytic acid under dilute "
            "conditions and remove water. Compare intermolecular condensation, "
            "enamine tautomerization and hydrolysis. No reduction included.",
            ("N" + "C" * (size - 2) + "C(=O)C",), ("CC1=N" + "C" * (size - 2) + "1", "O"),
        )
    for name, x in zip(_FURANS, ("Cl", "Br")):
        yield (
            name,
            "[OH;D1:1]-[c;R1;$(c1ccccc1):2]:[c;R1:3]-[CH;D2:4]=[O:5]."
            f"[{x}:6]-[CH2;D2:7]-[C;$(C(-[#6])-[#6]):8](=[O:9])"
            ">>[oH0:1]1:[c:2]:[c:3]:[cH:4]:[cH0:7]:1-[C:8](=[O:9]).[OH2:5].[*H:6]",
            "[o;R1:1]1:[c;R2:2]:[c;R2:3]:[cH;R1:4]:[c;R1:7]:1-[C;$(C(-[#6])-[#6]):8](=[O:9])"
            f">>[OH:1]-[c:2]:[c:3]-[CH:4]=O.{x}[CH2:7]-[C:8](=[O:9])",
            "Base-promoted Rap–Stoermer condensation. Model phenoxide displacement "
            "followed by intramolecular aldol addition and dehydration in one net "
            "operation. Check arrest at the ether, self-condensation and competing "
            "enolization. HX denotes acid captured by base.",
            ("Oc1ccccc1C=O", "CC(=O)C" + x), ("CC(=O)c1cc2ccccc2o1", "O", x),
        )


def _restrictions():
    common = {
        "charge": "[!+0]", "explicit hydrogen": "[#1]", "epoxide": "[O;r3]",
        "other carbonyl": "C=O.C=O", "thiol": "[SH]", "peroxide": "OO",
        "additional electrophile": "[C,S](=O)[F,Cl,Br,I]",
        "activated alkene": "C=C-C=O", "imine": "C=N",
    }
    return {
        _FORMAMIDE: {**common, "alkyl halide": "[CX4][Cl,Br,I]", "nitrile": "C#N",
                     "sulfur oxide": "S=O", "N-O bond": "NO", "other N-H": "[NH,NH2,nH;!$(N[CH]=O)]",
                     "aryl formamide": "cNC=O", "additional acyl group": "NC(=O)N"},
        **{name: {**common, "other amine": "[NH2].[NH,NH2,nH]", "other alcohol": "[OH]",
                  "alkyl halide": "[CX4][Cl,Br,I]"} for name in _IMINES},
        **{name: {**common, "additional OH": "[OH].[OH]", "amine": "[NH,NH2,nH]",
                  "multiple halides": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]",
                  "OH on haloketone": "[OH].[CX4][Cl,Br,I]"} for name in _FURANS},
    }
