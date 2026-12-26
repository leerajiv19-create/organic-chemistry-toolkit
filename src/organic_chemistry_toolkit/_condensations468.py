"""Reversible net condensations; retain atom sources, not inferred preferences."""

_MANNICH = "imidazoazine aminomethylation with an N-hydroxymethyl amine"
_OXIME = "activated aryl fluoride O-substitution with a ketoxime"
_CHROMAN = "chromanone formation from an ortho-hydroxyacetophenone and a ketone"
_TZD = "arylidene condensation with thiazolidine-2,4-dione"
_COUMARIN = ("salicylaldehyde condensation with dimethyl malonate",
             "salicylaldehyde condensation with diethyl malonate")
_REDUCE = ("reduction of a conjugated arylidene carbonyl",
           "reduction of an alpha-substituted arylidene carbonyl")
_FORMYL = "activated phenol formylation with DMF"
_BROMO = "phenolic ring bromination with molecular bromine"
_KETO = ("ketone condensation with O-methylhydroxylamine",
         "ketone condensation with O-ethylhydroxylamine")
_STEPS = (_MANNICH, _OXIME, _CHROMAN, _TZD, *_COUMARIN, *_REDUCE, _FORMYL, _BROMO, *_KETO)


def _families():
    from ._advanced_families import _ALKOXY_SITE

    # Recover the conjugated precursor, not an arbitrary alkene along a
    # saturated chain. Formal hydrogens are supplied during reduction.
    for name, h, start, goal in (
        (_REDUCE[0], 1, "CC(=O)C=Cc1ccccc1", "CC(=O)CCc1ccccc1"),
        (_REDUCE[1], 0, "O=C1NC(=O)C(=Cc2ccccc2)S1", "O=C1NC(=O)C(Cc2ccccc2)S1"),
    ):
        yield (
            name, f"[c:1]-[CH:2]=!@[C;H{h};X3;+0:3]-[C:4]=[O:5]"
            f">>[c:1]-[CH2:2]-[CH{h+1}:3]-[C:4]=[O:5]",
            f"[c:1]-[CH2:2]-!@[C@;H{h+1};X4;+0:3]-[C:4]=[O:5]"
            f">>[c:1]-[CH:2]=[CH{h}:3]-[C:4]=[O:5]",
            "Net conjugate reduction with a suitable transfer hydrogen donor, then protonation. "
            "Check carbonyl reduction, catalyst inhibition by sulfur or basic nitrogen and "
            "epimerization. Neither precursor geometry nor product face is assigned.",
            (start,), (goal,),
        )
    activated = "$(c1c([OH])cccc1),$(c1ccc([OH])cc1)"
    ring_h = "[cH;R1;" + activated + ":1]"
    ring_ipso = "[c;R1;" + activated + ":1]"
    # The aldehyde oxygen is introduced by hydrolysis, not by retaining
    # the DMF oxygen during Vilsmeier reagent formation.
    yield (
        _FORMYL, ring_h + ".[CH:2](=[0O])-[N:3]([CH3:4])[CH3:5]"
        ">>[cH0:1]-[CH:2]=O.[NH:3]([C:4])[C:5]",
        ring_ipso + "-[CH:2]=[0O]>>[cH:1].[CH:2](=O)N(C)C",
        "Vilsmeier activation of DMF, electrophilic capture and aqueous hydrolysis. "
        "Aldehyde oxygen comes from workup; phosphorus residues omitted. Check O attack, "
        "ortho/para competition and multiple formylation. No site preference.",
        ("Oc1ccccc1", "CN(C)C=O"), ("O=Cc1ccccc1O", "CNC"),
    )
    yield (
        _BROMO, ring_h + ".[Br;D1:2]-[Br;D1:3]>>[cH0:1]-[Br:2].[BrH:3]",
        ring_ipso + "-[Br:2]>>[cH:1].[Br:2]Br",
        "Limit bromine and compare open ortho and para sites. Protonate basic amines first, "
        "then neutralize. Check N-bromination, carbonyl alpha bromination and further substitution.",
        ("Oc1ccccc1", "BrBr"), ("Oc1ccccc1Br", "Br"),
    )
    for name, tail, alkyl in zip(_KETO, ("C", "CC"), ("[CH3:4]", "[CH2:4]-[CH3:5]")):
        ketone = "[C;D3;+0;$(C(-[#6])-[#6]):1]"
        yield (
            name, ketone + "=[O:6].[NH2:2]-[O:3]-" + alkyl +
            ">>[C:1]=[NH0:2]-[O:3]-" + alkyl + ".[OH2:6]",
            ketone + "=[NH0:2]-[O:3]-" + alkyl + ">>[C:1]=O.[NH2:2]-[O:3]-" + alkyl,
            "Mildly acidic condensation with free alkoxyamine. Protonate competing alkylamines. "
            "Check imine competition and hydrolysis. No E/Z preference.",
            ("CC(C)=O", tail+"ON"), (tail+"ON=C(C)C", "O"),
        )

    # C3 of the five-membered ring lies beside the fused neutral bridgehead N.
    site = "$(c1cnc2[n;D3]1:[c,n]:[c,n]:[c,n]:[c,n]:2)"
    amino = "[N;D3;+0;$(N(-[CX4])(-[CX4])-[CX4]):1]-[CH2;D2;+0:2]"
    yield (
        _MANNICH, amino + "-[OH;D1:3].[cH;R1;" + site + ":4]"
        ">>[N:1]-[CH2:2]-[cH0:4].[OH2:3]",
        amino + "-!@[c;R1;" + site + ":4]>>[N:1]-[CH2:2]O.[cH:4]",
        "Mild acid promotes water loss to a methylene iminium ion. C3 capture and "
        "deprotonation restore aromaticity. Check ring protonation, N capture, sulfide "
        "alkylation and further substitution. No isolated intermediate assumed.",
        ("CN(C)CO", "c1ccc2nccn2c1"), ("CN(C)Cc1cnc2ccccn12", "O"),
    )
    oxime = "[N;D2;+0:3]=[C;D3;+0;$(C(-[#6])-[#6]):4]"
    yield (
        _OXIME, _ALKOXY_SITE + "-[F:5].[OH;D1;+0:2]-" + oxime +
        ">>[c:1]-[OH0:2]-[N:3]=[C:4].[FH:5]",
        _ALKOXY_SITE + "-!@[O;D2;+0:2]-" + oxime + ">>[c:1]F.[OH:2]-[N:3]=[C:4]",
        "Form the oximate with base. O attack at activated aryl fluoride and elimination "
        "give an oxime ether. HF denotes an acid equivalent trapped by base. Check N attack, "
        "competing activated sites and oxime isomerization.",
        ("N#Cc1ccc(F)cc1", "CC(C)=NO"), ("CC(C)=NOc1ccc(C#N)cc1", "F"),
    )
    # The phenolic oxygen closes onto the original ketone carbon. Only
    # its two carbon neighbours are retained, including cyclic tethers.
    phenol = "[OH;D1;+0:1]-[c;R1;$(c1ccccc1):2]:[c;R1:3]-[C:4](=[O:5])-[CH3:6]"
    ketone = "[C;D3;+0;$(C(-[#6])-[#6]):7]=[O;D1:8]"
    chroman = "[O;R1:1]1-[c;R2;$(c1ccccc1):2]:[c;R2:3]-[C:4](=[O:5])-[CH2:6]-[C;D4;$(C(-[#6])(-[#6])-[#6]):7]-1"
    yield (
        _CHROMAN, phenol + "." + ketone + ">>" + chroman + ".[OH2:8]",
        chroman + ">>[OH:1]-[c:2]:[c:3]-[C:4](=[O:5])-[CH3:6].[C:7]=O",
        "Base-catalysed cross condensation then intramolecular oxa-Michael addition "
        "and neutral workup. Check self-condensation, competing enolates and retro-addition. "
        "No facial preference assigned.",
        ("CC(=O)c1ccccc1O", "O=C1CCCCC1"), ("O=C1CC2(CCCCC2)Oc2ccccc21", "O"),
    )
    ring = "1-[S:4]-[C:5](=[O:6])-[NH:7]-[C:8]-1=[O:9]"
    yield (
        _TZD, "[c:1]-[CH:2]=[O:10].[CH2:3]" + ring + ">>[c:1]-[CH:2]=[CH0:3]" + ring + ".[OH2:10]",
        "[c:1]-[CH:2]=!@[CH0:3]" + ring + ">>[c:1]-[CH:2]=O.[CH2:3]" + ring,
        "Knoevenagel condensation at C5 with mild base, then dehydration and neutral "
        "workup. Check conjugate addition and E/Z isomers; no geometry assigned.",
        ("O=Cc1ccccc1", "O=C1CSC(=O)N1"), ("O=C1NC(=O)SC1=Cc1ccccc1", "O"),
    )
    for name, alkyl, arm, leaving in zip(_COUMARIN, ("C", "CC"), ("[CH3:9]", "[CH2:9][CH3:10]"),
                                         ("[CH3:14]", "[CH2:14][CH3:15]")):
        ester = "[C:11](=[O:12])-[O:13]-" + leaving
        start = "[OH:1]-[c;R1;$(c1ccccc1):2]:[c;R1:3]-[CH:4]=[O:16]"
        malonate = "[CH2:5](-[C:6](=[O:7])-[O:8]-" + arm + ")-" + ester
        product = "[o;R1:1]1:[c;R2;$(c1ccccc1):2]:[c;R2:3]:[cH:4]:[c:5](-" + ester + "):[c:6]:1=[O:7]"
        yield (
            name, start + "." + malonate + ">>" + product + ".[OH2:16].[OH:8]-" + arm,
            product + ">>[OH:1]-[c:2]:[c:3]-[CH:4]=O.[CH2:5](-[C:6](=[O:7])O" + alkyl + ")-" + ester,
            "Mild base, condensation and water loss, then ortho phenolic lactonization "
            "with loss of alcohol. Check competing ester exchange and hydrolysis. "
            "Either malonate carbonyl can enter the ring.",
            ("O=Cc1ccccc1O", alkyl+"OC(=O)CC(=O)O"+alkyl),
            (alkyl+"OC(=O)c1cc2ccccc2oc1=O", "O", alkyl+"O"),
        )


def _restrictions():
    common = {"charged site": "[!+0]", "thiol": "[SH]", "acyl or sulfonyl halide": "[C,S](=O)[F,Cl,Br,I]",
              "epoxide": "[O;r3]", "alkyl halide": "[CX4][Cl,Br,I]", "isotopic H": "[#1;!0*]",
              "free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]", "aromatic NH": "[nH]"}
    carbonyl = "[C;X3;!$(C-[!#6])]=O"
    single = {**common, "competing carbonyl": carbonyl+"."+carbonyl,
              "multiple OH": "[OH].[OH]", "free acid": "C(=O)[OH]"}
    return {
        _FORMYL: {**common, "other carbonyl": "C=O.C=O", "carbonyl on phenol": "c[OH].C=O",
                  "acid-sensitive group": "[$([CX4](O)O),$(O[Si])]", "alcohol": "[CX4][OH]"},
        _BROMO: {**common, "free amine": "[NH,NH2;!$([NH2]-[CH2]-c)]",
                 "alkene": "C=C", "alkyne": "C#C", "sulfide": "[SX2]", "aldehyde": "[CH]=O"},
        **{n: {**common, "additional alkene": "C=C.C=C", "alkyne": "C#C",
               "aldehyde": "[CH]=O", "imine": "C=N", "vinyl halide": "C=C[Cl,Br,I]"}
           for n in _REDUCE},
        **{name: {**single, "free amine": "[NX3;H1,H2;!$(N[C,S,P]=[O,S]);!$(N-O);!$([NH2][CH2]c)]",
                  "conjugated carbonyl": "C=C-C=O", "additional alkoxyamine": "NO.NO"}
           for name in _KETO},
        _MANNICH: {**single, "other carbonyl": carbonyl, "competing phenol": "c[OH]"},
        _OXIME: {**common, "competing OH": "[OH;!$(ON=C)]", "second oxime": "N=C.N=C",
                 "aldehyde": "[CH]=O", "oxime on fluoroarene": "ON=C.cF"},
        _CHROMAN: {**single, "aldehyde": "[CH]=O", "hydroxy ketone": "[OH][CX4]",
                   "enone": "C=C-C=O", "phenol on second ketone": "c[OH].C(=O)[CX4;!H3]"},
        _TZD: {**single, "other activated alkene": "C=C-C=O"},
        **{n: {**single, "additional ester": "C(=O)O.C(=O)O.C(=O)O"} for n in _COUMARIN},
    }
