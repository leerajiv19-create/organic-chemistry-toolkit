"""Explicit group transfers with matched donor identities in both directions."""

_CYANO = "aldehyde transcyanation with acetone cyanohydrin"
_NITRILE = "nitrile alpha alkylation with a primary iodide"
_PHOSGENE = "primary amine conversion to isocyanate with phosgene"
_UREA = "secondary amino alcohol N-capture of an isocyanate"
_CARBAMATE = "secondary amino alcohol O-capture of an isocyanate"
_BOC = "aromatic amine protection with explicit Boc2O"
_AZINES = ("fluoroazine substitution with a free amine",
           "bromoazine substitution with a free amine",
           "methylsulfonyl azine substitution with a free amine",
           "chloroazine substitution with an aromatic amine",
           "iodoazine substitution with a free amine")
_STEPS = (_CYANO, _NITRILE, *_AZINES, _PHOSGENE, _UREA, _CARBAMATE, _BOC)


def _families():
    from ._advanced_families import _activated_ipso, _AZINE_SITES

    yield (
        _CYANO,
        "[CH;D2;+0;$(C-[#6]):1]=[O;D1;+0:2]."
        "[CH3:5]-[C;D4;+0:6](-[CH3:7])(-[OH;D1;+0:8])-[C:3]#[N:4]"
        ">>[CH:1]([OH:2])-[C:3]#[N:4].[C:5]-[C:6](-[C:7])=[OH0:8]",
        "[CH;D3;+0;$(C(-[#6])-[#6]):1](-[OH;D1;+0:2])-[C:3]#[N:4]"
        ">>[CH:1]=[OH0:2].CC(C)(O)-[C:3]#[N:4]",
        "Reversible cyanide transfer from acetone cyanohydrin, followed by proton transfer. "
        "Acetone retains the donor oxygen. No facial preference or conversion assumed.",
        ("CCC=O", "CC(C)(O)C#N"), ("CCC(O)C#N", "CC(C)=O"),
    )
    # Destroy local tetrahedral configuration during deprotonation.
    alpha = "[C@;X4;+0;!$(C-[!#6]);!H0:1](-[C:2]#[N:3])"
    primary = "[C;X4;H2,H3;+0;!$(C-[!#6;!I]);!$(C-[CX4]([#6])([#6])[#6]):4]"
    yield (
        _NITRILE, alpha + "." + primary + "-[I:5]>>[C:1](-[C:2]#[N:3])-[C:4].[IH:5]",
        "[C@;X4;+0;!$(C-[!#6]):1](-[C:2]#[N:3])-!@[C;X4;H2,H3;+0;!$(C-[!#6]):4]" +
        ">>[C:1]-[C:2]#[N:3].[C:4]I",
        "Preform the nitrile-stabilized anion with strong base before methyl or primary iodide. "
        "HI is formal bookkeeping before base capture. Check overalkylation and loss of "
        "configuration at the deprotonated carbon.",
        ("CCC#N", "CI"), ("CC(C)C#N", "I"),
    )
    site = _activated_ipso(*_AZINE_SITES)
    free = "[N;X3;+0;H1,H2;$(N-[CX4,c]);!$(N-[!#6]);!$(N-[CX3,CX2]):3]"
    bound = "[N;X3;+0;H0,H1;!$(N-[!#6]);!$(N-[CX3,CX2]):3]"
    for name, leaving, restore, acid, example, other in (
        (_AZINES[0], "[F:2]", "F", "[FH:2]", "Fc1ccncc1", "F"),
        (_AZINES[1], "[Br:2]", "Br", "[BrH:2]", "Brc1ccncc1", "Br"),
        (_AZINES[2], "[S;D4;+0:2](=[O:4])(=[O:5])-[CH3:6]", "S(=O)(=O)C",
         "[S:2](=[O:4])(-[OH:5])-[C:6]", "CS(=O)(=O)c1ccncc1", "CS(=O)O"),
        (_AZINES[3], "[Cl:2]", "Cl", "[ClH:2]", "Clc1ccncc1", "Cl"),
        (_AZINES[4], "[I:2]", "I", "[IH:2]", "Ic1cnccn1", "I"),
    ):
        aromatic = name == _AZINES[3]
        nucleophile = "[NH2;D1;+0;$(N-c):3]" if aromatic else free
        adduct = "[NH;D2;+0;$(N(-c)-c):3]" if aromatic else bound
        yield (
            name, site + "-" + leaving + "." + nucleophile + ">>[c:1]-[N:3]." + acid,
            site + "-!@" + adduct + ">>[c:1]" + restore + ".[N:3]",
            "Net SNAr ortho or para to azine nitrogen. Free primary or secondary amine, "
            "base, polar medium. Formal acid before neutralization. Check other activated "
            "sites, repeat substitution and ester aminolysis. No site preference assigned." +
            (" Check sufficient ring activation; iodide alone does not ensure displacement."
             if name == _AZINES[4] else ""),
            (example, "Nc1ccccc1" if aromatic else "CNC"),
            ("c1ccc(Nc2ccncc2)cc1" if aromatic else
             "CN(C)c1cnccn1" if name == _AZINES[4] else "CN(C)c1ccncc1", other),
        )
    nco = "[NH0;X2;+0;$(N-[CX4,c]):1]=[C;D2;+0:2]=[O;D1;+0:3]"
    yield (
        _PHOSGENE,
        "[NH2;D1;+0;$(N-[CX4,c]):1].[O:3]=[C:2](-[Cl:4])-[Cl:5]"
        ">>[NH0:1]=[C:2]=[O:3].[ClH:4].[ClH:5]",
        nco + ">>[NH2:1].[O:3]=[C:2](Cl)Cl",
        "Formal carbonyl transfer through a carbamoyl chloride with base capture of two HCl. "
        "Check water sensitivity and capture by residual amine. No selectivity assumed.",
        ("Nc1ccccc1", "O=C(Cl)Cl"), ("O=C=Nc1ccccc1", "Cl", "Cl"),
    )
    # Retain the N/O tether in both directions. These are competing net
    # events on a single secondary amino alcohol, not two separate feeds.
    tether = "-[CX4:5]-[CX4:6]-"
    amine = "[NH;D2;+0;$(N(-[CX4])-[CX4]):4]"
    donor = "[NH;D2;+0;$(N-[CX4,c]):1]-[C:2](=[O:3])"
    for name, product, example in (
        (_UREA, donor + "-!@[N;D3;+0;$(N(-[CX4])-[CX4]):4]" + tether + "[OH:7]", "CCNC(=O)N(C)CCO"),
        (_CARBAMATE, donor + "-!@[O;D2;+0:7]" + "-[CX4:6]-[CX4:5]-" + amine, "CCNC(=O)OCCNC"),
    ):
        reactants = nco + "." + amine + tether + "[OH;D1;+0:7]"
        yield (
            name, reactants + ">>" + product, product + ">>" + reactants,
            "Dry single addition then proton transfer. Compare N capture (urea) and O capture "
            "(carbamate). Free amine can outcompete alcohol; a formal O adduct is not a "
            "selective synthesis. Check cyclization and further addition.",
            ("CCN=C=O", "CNCCO"), (example,),
        )
    tert = "[C;X4;$(C([CH3])([CH3])[CH3]):7]"
    half = "[C:4](=[O:5])-[O:6]-" + tert
    leaving = "[C;X4;$(C([CH3])([CH3])[CH3]):8]-[O:9]-[C:10](=[O:11])-[O:12]-"
    yield (
        _BOC,
        "[NH2;D1;+0;$(N-c):1]." + leaving + half +
        ">>[NH:1]-[C:4](=[O:5])-[O:6]-[C:7].[C:8]-[OH:9].[O:11]=[C:10]=[O:12]",
        "[NH;D2;+0;$(N-c):1]-!@" + half +
        ">>[NH2:1].CC(C)(C)OC(=O)O-[C:4](=[O:5])-[O:6]-[C:7]",
        "Boc2O with base and acyl transfer catalysis; weak aromatic amines may require activation. "
        "Check ring N capture, double protection and tautomerism. Neutral workup.",
        ("Nc1ccccc1", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"),
        ("CC(C)(C)OC(=O)Nc1ccccc1", "CC(C)(C)O", "O=C=O"),
    )


def _restrictions():
    nh = "[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S])]"
    common = {"acyl halide": "C(=O)[Cl,Br,F]", "free thiol": "[SH]",
              "charged species": "[!+0]", "epoxide": "[O;r3]", "isotopic H": "[#1;!0*]"}
    amine = {**common, "multiple amines": nh + "." + nh, "alkyl halide": "[CX4][Cl,Br,I]",
             "competing carbonyl": "[$([CH]=O),$([#6]C(=O)[#6])]", "sulfonyl halide": "S(=O)(=O)Cl",
             "competing NH": "[nH]", "free OH": "[OH]"}
    capture = {**amine, "free OH": "[OH].[OH]", "multiple donors": "N=C=O.N=C=O",
               "amino isocyanate": "N=C=O.[NH,NH2,OH]"}
    return {
        _CYANO: {**common, "multiple aldehydes": "[CH]=O.[CH]=O", "free amine": nh,
                 "competing ketone": "[#6]C(=O)[#6]", "conjugated acceptor": "C=C-C=O"},
        _NITRILE: {**common, "protic group": "[OH,NH,NH2,nH]", "carbonyl": "C=O",
                   "competing halide": "[CX4][Cl,Br,I].[CX4][Cl,Br,I]", "terminal alkyne": "[CH]#C",
                   "haloalkyl nitrile": "C#N.[CX4][Cl,Br,I]", "multiple nitriles": "C#N.C#N"},
        **{name: {**amine, "anhydride": "C(=O)OC(=O)"} for name in _AZINES},
        _PHOSGENE: {**amine, "acyl halide": "[#6]C(=O)[Cl,Br,F]", "other NH": "[NH]"},
        _UREA: capture.copy(), _CARBAMATE: capture.copy(), _BOC: amine.copy(),
    }
