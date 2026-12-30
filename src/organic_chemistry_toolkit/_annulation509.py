"""Cyclocondensation across adjacent amino and primary carboxamide sites."""

_STEPS = tuple(f"fused pyrimidinone from an ortho-amino carboxamide and a {arm} ester"
               for arm in ("methyl", "ethyl"))


def _families():
    # Preserve the original aromatic edge. The amide N becomes N3, the
    # exocyclic amino N becomes N1, and the ester acyl carbon becomes C2.
    amino = ("[NH2;D1;+0:1]-[c;R1:2]:[c;R1:3]-[C;D3:4](=[O;D1:5])-[NH2;D1;+0:6]")
    fused = ("[nH0;D2;R1:1]1:[c;R2:2]:[c;R2:3]:[c;R1:4](=[O:5]):[nH;R1:6]:"
             "[c;R1;$(c-[#6]):7]:1")
    for name, group, arm in zip(_STEPS, ("C", "CC"), ("[CH3:10]", "[CH2:10]-[CH3:11]")):
        yield (
            name,
            amino + ".[C;D3;$(C-[#6]):7](=[O;D1:8])-!@[O;D2:9]-" + arm +
            ">>[nH0:1]1:[c:2]:[c:3]:[c:4](=[O:5]):[nH:6]:[c:7]:1.[OH2:8].[OH:9]-" + arm,
            fused + ">>[NH2:1]-[c:2]:[c:3]-[C:4](=[O:5])-[NH2:6].[C:7](=O)O" + group,
            "Assume base-promoted acyl transfer and cyclodehydration on heating, "
            "then neutralize. The amide oxygen remains at C4. Check incomplete "
            "acylation, ester hydrolysis and lactam/lactim tautomerism. The reverse "
            "ester arm is a hypothesis requiring a real feed.",
            ("Nc1ccccc1C(=O)N", "CC(=O)O" + group), ("Cc1nc2ccccc2c(=O)[nH]1", "O", group + "O"),
        )


def _restrictions():
    shared = {
        "charged atom": "[!+0]", "explicit hydrogen": "[#1]", "other carbonyl": "C=O.C=O",
        "other NH": "[NH,nH]", "additional amino group": "[NH2].[NH2].[NH2]",
        "amine on ester": "C(=O)O.[NH2]", "competing nucleophile": "[OH,SH]",
        "alkyl halide": "[CX4][Cl,Br,I]", "activated alkene": "C=C-C=O",
        "epoxide": "[O;r3]", "nitrile": "C#N", "sulfonyl halide": "S(=O)(=O)[F,Cl,Br,I]",
    }
    return {name: shared.copy() for name in _STEPS}
