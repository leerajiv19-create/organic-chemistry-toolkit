"""Net aldoxime oxidation and intermolecular nitrile oxide [3+2] capture."""

_STEPS = tuple(
    f"aldoxime oxidative cycloaddition with a terminal alkene (substitution at isoxazoline C{pos})"
    for pos in (5, 4)
)
_RIVALS = dict(zip(_STEPS, reversed(_STEPS)))
_ENONE = "enone cyclocondensation with hydroxylamine to an isoxazoline"


def _enone_family():
    # The beta carbon becomes C5; the original ketone oxygen leaves in water.
    # Only acyclic enones with one alpha H and a substituted beta carbon.
    beta = "[C;R0;+0;H0,H1;!$(C-[!#6]);$(C-[#6]):5]"
    yield (
        _ENONE,
        "[C;D3;R0;+0;!$(C(-[!#6])=O):3](=[O;D1:6])-[CH;R0:4]=" + beta +
        ".[NH2;D1;+0:2]-[OH;D1;+0:1]>>[C:3]1=[NH0:2]-[OH0:1]-[C:5]-[CH2:4]-1.[OH2:6]",
        "[C;R1;D3;+0;$(C-!@[#6]):3]1=[N;D2;+0:2]-[O;D2;+0:1]-"
        "[C;R1;X4;H0,H1;+0;!$(C-!@[!#6]):5]-[CH2;R1:4]-1"
        ">>[C:3](=O)-[CH:4]=[C:5].[NH2:2]-[OH:1]",
        "Condense with hydroxylamine and warm under mildly basic conditions for ring closure. "
        "Net oxime formation and intramolecular O-addition across the conjugated alkene. "
        "Check incomplete closure, alternate addition and oxidation. No face preference.",
        ("CC(=O)C=CC", "NO"), ("CC1=NOC(C)C1", "O"),
    )


def _families():
    # Maps 1–3 follow ring numbering. Map 4 always tracks terminal CH2,
    # map 5 the carbon-substituted end, independent of ring orientation.
    oxime = "[OH;D1;+0:1]-[N;D2;+0:2]=[CH;D2;+0;$(C-[#6]):3]"
    substituted = "$(C-!@[#6]);!$(C-!@[!#6])"
    alkene = f"[CH2;D1;+0:4]=[C;X3;R0;+0;{substituted}:5]"
    ring = "[O;D2;R1;+0:1]1-[N;D2;R1;+0:2]=[C;D3;R1;+0;$(C-!@[#6]):3]"
    ends = {4: "[CH2;D2;R1;+0:4]", 5: f"[C;X4;R1;+0;{substituted}:5]"}
    for name, a, b, product in zip(_STEPS, (4, 5), (5, 4), ("CC1=NOC(C)C1", "CC1=NOCC1C")):
        yield (
            name,
            oxime + "." + alkene + f">>[OH0:1]1-[N:2]=[CH0:3]-[C:{a}]-[C:{b}]-1",
            ring + "-" + ends[a] + "-" + ends[b] + "-1>>[OH:1]-[N:2]=[CH:3].[CH2:4]=[C:5]",
            "Add aqueous sodium hypochlorite slowly to the cooled aldoxime with the "
            "terminal alkene present. Trap the in-situ nitrile oxide by [3+2] addition. "
            "Net loss of the oxime O-H and C-H hydrogens; NaCl and water from oxidation "
            "omitted. Compare both regioisomers without ranking or facial assignment. "
            "Check dipole dimerization and competing alkene chlorination.",
            ("CC=NO", "C=CC"), (product,),
        )


def _restrictions():
    rules = {name: {
        "charge": "[!+0]",
        "additional oxime": "C=N-O.C=N-O",
        "olefin on oxime partner": "C=N-O.C=C",
        "multiple alkenes": "C=C.C=C",
        "alkyne": "C#C",
        "free amine or NH": "[NX3,nH;!$(N-C=O)]",
        "other hydroxyl": "[OH;!$(O-N=C)]",
        "oxidizable sulfur": "[SX2,SH]",
        "peroxide": "OO",
        "aldehyde": "[CH]=O",
        "acyl halide": "C(=O)[F,Cl,Br,I]",
    } for name in _STEPS}
    rules[_ENONE] = {
        "charge": "[!+0]", "additional carbonyl": "C=O.C=O", "nitrile": "C#N",
        "additional alkene": "C=C.C=C", "alkyne": "C#C", "alkyl halide": "[CX4][Cl,Br,I]",
        "free amine": "[NX3;!$(N-O)]", "epoxide": "[O;r3]", "protic site": "[OH;!$(ON)]",
        "other hydroxylamine": "N-O.C=O", "thiol": "[SH]", "peroxide": "OO",
        "cumulene": "C=C=C", "isotopic hydrogen": "[#1;!0*]",
    }
    return rules
