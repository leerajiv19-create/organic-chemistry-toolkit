"""Explicit bromine transfer and cyclocondensation at adjacent F and CHO."""

_BROMINE = "alkoxybenzene ring bromination with molecular bromine"
_RING = "2-aminoquinazoline from ortho-fluorobenzaldehyde and guanidine"
_STEPS = (_BROMINE, _RING)


def _families():
    # Anchor at the C-H site; two directing groups can point to the same
    # carbon. Do not count the number of matching directors as a preference.
    ether = "[O;D2;+0]-[CX4]"
    directed = f"$(c1c({ether})cccc1),$(c1ccc({ether})cc1)"
    yield (
        _BROMINE,
        f"[cH;D2;R1;+0;{directed}:1].[Br;D1;+0:2]-[Br;D1;+0:3]"
        ">>[cH0:1]-[Br:2].[BrH:3]",
        f"[cH0;D3;R1;+0;{directed}:1]-[Br;D1;+0:2]>>[cH:1].[Br:2]-Br",
        "Cold molecular bromine in methanol, then quench excess bromine. "
        "Model one electrophilic substitution ortho or para to alkoxy. "
        "HBr is the formal coproduct before workup. Compare open sites, "
        "further bromination and possible aldehyde oxidation.",
        ("COc1ccc(C=O)cc1", "BrBr"), ("COc1ccc(C=O)cc1Br", "Br"),
    )
    # Preserve the shared aromatic edge. The aldehyde carbon becomes C4;
    # C2 and all three nitrogens come from the same guanidine molecule.
    guanidine = "[NH2;D1;+0:6]-[C;D3;+0:7](=[NH;D1;+0:8])-[NH2;D1;+0:9]"
    yield (
        _RING,
        "[c;R1;D3;$(c1ccccc1):1](-[F;D1;+0:5]):[c;R1;D3:2]-[CH;D2;+0:3]=[O;D1;+0:4]."
        + guanidine +
        ">>[c:1]1:[c:2]:[cH:3]:[nH0:6]:[c:7](-[NH2:9]):[nH0:8]:1.[OH2:4].[FH:5]",
        "[c;R2;D3;$(c1ccccc1):1]1:[c;R2;D3:2]:[cH;R1:3]:[n;D2;+0:6]:"
        "[c;R1:7](-[NH2;D1;+0:9]):[n;D2;+0:8]:1"
        ">>[c:1](-F):[c:2]-[CH:3]=O.[NH2:6]-[C:7](=[NH:8])-[NH2:9]",
        "Heat with available free guanidine in dimethylacetamide, then work up. "
        "Net aldehyde condensation and aromatic fluoride displacement form the "
        "quinazoline. Water and HF are formal coproducts before neutralization. "
        "N mapping follows the drawn tautomer; proton exchange is not simulated. "
        "Check other activated halides, incomplete cyclization and protonation.",
        ("O=Cc1ccccc1F", "N=C(N)N"), ("Nc1ncc2ccccc2n1", "O", "F"),
    )


def _restrictions():
    common = {
        "charged species": "[!+0]", "protic or sulfur site": "[OH,nH,#16]",
        "additional carbonyl": "C=O.C=O", "non-aldehyde carbonyl": "[C;!H1]=O",
        "alkene or alkyne": "[$(C=C),$(C#C)]", "epoxide": "[O;r3]",
    }
    return {
        _BROMINE: {**common, "amine or azine": "[N,n;!$(N#C)]", "peroxide": "OO",
                   "additional aromatic ring": "c1ccccc1.c1ccccc1"},
        _RING: {**common, "other nitrogen on substrate": "C=O.[#7]",
                "alkyl halide": "[CX4][Cl,Br,I]",
                "para halide": "[CH](=O)c1ccc([F,Cl,Br,I])cc1",
                "competing ortho halide": "[CH](=O)c1c([Cl,Br,I])cccc1"},
    }
