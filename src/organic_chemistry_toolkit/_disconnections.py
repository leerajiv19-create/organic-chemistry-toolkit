"""Curated inverses. Product-side constraints are explicit, not reversed SMARTS guesses."""

from ._fluoride495 import _REDUCE
from ._capture501 import _REDUCTIONS

_DEOXYGENATIONS = ("Clemmensen reduction", "Wolff-Kishner reduction")
# A carbonyl can replace a methylene, not a methyl group or a CH bearing
# three substituents. Keep both C-C bonds and any carbon isotope intact.
_ALKYL_KETONE = "[CX4:1]-[CH2;D2;+0;!r3:2]-[CX4:3]>>[C:1]-[CH0:2](=O)-[C:3]"


# Each row includes a small product witness for forward-replay checks.
_inverses = {
    "C-C disconnection": [
        # The last alpha hydrogen was consumed in forming the C-C bond.
        # Break only the acyclic aldol bond; neither centre records the
        # configuration of the planar enolate or aldehyde.
        ("aldol addition", "[C@;X4;H0;+0:1](-[C:2]=[O:3])-!@[C@H;+0:4]-[OH:5]>>[CH:1]-[C:2]=[O:3].[CH:4]=[OH0:5]", "COC(=O)C(C)(C)C(O)c1ccccc1"),
        ("four-membered enolate closure", "[C;$(C(C(=O)O[#6])C(=O)O[#6]):2]1[CH2:3][CH2:4][CH2:5]1>>[C:2][CH2:3][CH2:4][CH2:5]Cl", "CCOC(=O)C1(CCC1)C(=O)OCC"),
        ("five-membered enolate closure", "[C;$(C(C(=O)O[#6])C(=O)O[#6]):2]1[CH2:3][CH2:4][CH2:5][CH2:6]1>>[C:2][CH2:3][CH2:4][CH2:5][CH2:6]Cl", "CCOC(=O)C1(CCCC1)C(=O)OCC"),
        ("malonic ester alkylation", "[C:1](=[O:5])([O:6][#6:7])[CX4:2]([C:3](=[O:8])[O:9][#6:10])!@[CH2,CH3:4]>>[C:1](=[O:5])([O:6][#6:7])[C:2][C:3](=[O:8])[O:9][#6:10].[C:4]Br", "CCOC(=O)C(C)C(=O)OCC"),
        ("acetoacetic ester alkylation", "[CH3:1][C:2](=[O:6])[CX4:3]([C:4](=[O:7])[O:8][#6:9])!@[CH2,CH3:5]>>[C:1][C:2](=[O:6])[C:3][C:4](=[O:7])[O:8][#6:9].[C:5]Br", "CCOC(=O)C(C)C(C)=O"),
        ("ester enolate acylation", "[#6:5][C:6](=[O:7])!@[CX4:1][C:2](=[O:3])[O:8][#6:4]>>[C:1][C:2](=[O:3])[O:8][#6:4].[#6:5][C:6](=[O:7])Cl", "CCOC(=O)CC(C)=O"),
        ("Grignard addition", "[CH2:1]([OH:2])!@[#6:3]>>[CH2:1]=[OH0:2].[#6:3][Mg]Br", "CCO"),
        ("Grignard nitrile addition", "[#6:1][C:2](=O)!@[#6:3]>>[#6:1][C:2]#N.[#6:3][Mg]Br", "CCC(C)=O"),
        ("organolithium nitrile addition", "[#6:1][C:2](=O)!@[#6:3]>>[#6:1][C:2]#N.[#6:3][Li]", "CCC(C)=O"),
        ("acetylide carbonyl addition", "[C:1]#[C:2]!@[CX4:3][OH:4]>>[C:1]#[CH:2].[C:3]=[O:4]", "C#CC(C)O"),
        ("enolate alkylation", "[CX4:1]([C:2]=[O:3])!@[CH2,CH3:4]>>[C:1][C:2]=[O:3].[C:4]Br", "CCCCC(C)=O"),
        ("Kumada coupling", "[c:1]-!@[#6:2]>>[c:1]Br.[#6:2][Mg]Br", "CCc1ccccc1"),
        ("Stille coupling", "[c:1]-!@[#6:2]>>[c:1]Br.[#6:2][Sn](C)(C)C", "C=Cc1ccccc1"),
        ("cyanohydrin formation", "[CX4:1]([OH:2])C#N>>[C:1]=[OH0:2]", "CC(O)C#N"),
        ("Wittig methylenation", "[C:1]=[CH2]>>[C:1]=O", "C=C(C)C"),
        ("Wittig ethylidenation", "[C:1]=[CH][CH3]>>[C:1]=O", "CC=CC"),
        ("Wittig isopropylidenation", "[C:1]=C([CH3])[CH3]>>[C:1]=O", "CC=C(C)C"),
        # Remove the alpha H explicitly even when it is written as [C@H].
        ("conjugate methyl addition", "[CH3][CX4:1][CH2;X4:2][C:3](=[O:4])[#6:5]>>[C:1]=[CH:2][C:3](=[O:4])[#6:5]", "CCCC(C)=O"),
        ("conjugate methyl addition", "[CH3][CX4:1][CH;X4:2][C:3](=[O:4])[#6:5]>>[C:1]=[CH0:2][C:3](=[O:4])[#6:5]", "CCC(C)C(C)=O"),
        ("alkene cyclopropanation", "[C:1]1[C:2][CH2]1>>[C:1]=[C:2]", "CC1CC1"),
        ("photochemical 2+2", "[C:1]1[C:2][C:3][C:4]1>>[C:1]=[C:2].[C:3]=[C:4]", "CC1CCC1"),
    ],
    "Reagent preparation": [
        ("Grignard formation", "[#6:1][Mg][Br,Cl,I:2]>>[#6:1][*:2]", "CC[Mg]Br"),
        ("organolithium formation", "[#6:1][Li]>>[#6:1]Br", "CC[Li]"),
        ("Wittig ylide formation", "[CH-:1][P+](c1ccccc1)(c1ccccc1)c1ccccc1>>[CH2+0:1]Br", "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("Wittig ylide formation", "[CH2-:1][P+](c1ccccc1)(c1ccccc1)c1ccccc1>>[CH3+0:1]Br", "[CH2-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("terminal acetylide formation", "[C-:1]#[C:2]>>[CH+0:1]#[C:2]", "CC#[C-]"),
    ],
    "Acyl substitution": [
        ("malonic acid derivative decarboxylation",
         "[C:1](=[O:2])([OH;D1;+0:3])[CX4;!H0;+0;!$(C-[!#6]):4]"
         ">>[C:1](=[O:2])([OH:3])[C:4]C(=O)O", "CC(C)C(=O)O"),
        ("alcohol acylation with acid chloride",
         "[CX4:1]-[O;D2;+0:2]-!@[C:4](=[O:5])-[#6:3]>>[C:1][OH:2].[#6:3][C:4](=[O:5])Cl",
         "CCOC(=O)c1ccccc1"),
        # The lost alcohol is not identifiable from the acid alone.
        *[("ester hydrolysis", "[#6:1][C:2](=[O:3])[OH;D1;+0]>>[#6:1][C:2](=[O:3])O" + arm,
           "CCC(=O)O") for arm in ("C", "CC")],
        ("mixed anhydride formation", "[#6:1][C:2](=[O:3])!@[O:4][C:5](=[O:6])[#6:7]>>[#6:1][C:2](=[O:3])Cl.[O-:4][C:5](=[O:6])[#6:7]", "CCC(=O)OC(C)=O"),
        ("phenol acylation with acid chloride", "[c:1][O:2]!@[C:4](=[O:5])[#6:3]>>[c:1][OH:2].[#6:3][C:4](=[O:5])Cl", "CC(=O)Oc1ccccc1"),
        ("alcohol benzoylation", "[CX4:1][O:2]C(=O)c1[cH][cH][cH][cH][cH]1>>[C:1][OH:2]", "CCOC(=O)c1ccccc1"),
        ("acid chloride aminolysis", "[#6:1][C:2](=[O:3])!@[NX3;H0,H1;+0:4]>>[#6:1][C:2](=[O:3])Cl.[N:4]", "CC(=O)NCC"),
        *[("ester aminolysis",
           f"[C;X3;+0;$(C-[#6]),$([CH]):1](=[O:2])-!@[NX3;{bound};+0;!$(N(C=O)C=O):3]"
           f">>[C:1](=[O:2])O{arm}.[{free}:3]", witness)
          for arm in ("C", "CC") for bound, free, witness in
          (("H0", "NH", "CC(=O)N(C)C"), ("H1", "NH2", "CC(=O)NC"))],
        # Recover an intact chloroformate. Do not sever a cyclic carbamate,
        # an imide or a urea, or exchange the alkoxy/aryloxy substituent.
        ("acid chloride aminolysis",
         "[O;D2;+0;$(O-[CX4,c]);!$(O-C([#6])([#6])[#6]):1]-[C;D3;+0:2](=[O;D1:3])-!@"
         "[NX3;H0,H1;+0;$(N-[CX4,c]);!$(N-[!#6]);!$(N(C=O)C=O):4]"
         ">>[O:1]-[C:2](=[O:3])Cl.[N:4]", "CCOC(=O)N(C)CC"),
        ("carboxylic acid to amide", "[#6:1][C:2](=[O:3])[NH2]>>[#6:1][C:2](=[O:3])O", "CCC(N)=O"),
        ("anhydride condensation", "[#6:1][C:2](=[O:3])!@[O:4][C:5](=[O:6])[#6:7]>>[#6:1][C:2](=[O:3])O.[OH:4][C:5](=[O:6])[#6:7]", "CC(=O)OC(C)=O"),
        ("nitrile partial hydrolysis", "[#6:1][C:2](=O)[NH2:3]>>[#6:1][C:2]#[NH0:3]", "CCC(N)=O"),
        ("amide dehydration", "[#6:1][C:2]#[N:3]>>[#6:1][C:2](=O)[NH2:3]", "CCC#N"),
        ("delta lactonization", "[O:1]1[CX4:2][CX4:3][CX4:4][CX4:5][C:6]1=[O:7]>>[OH:1][C:2][C:3][C:4][C:5][C:6](=[O:7])O", "O=C1OCCCC1"),
        ("cyanohydrin hydrolysis", "[CX4:1]([OH:2])[C:3](=O)[OH]>>[C:1]([OH:2])[C:3]#N", "CC(O)C(=O)O"),
    ],
    "Reduction": [
        *((name, "[CH2;D2;+0;$(C-[#6]):1]-[NH2;D1;+0:2]>>[CH0:1]#[NH0:2]", "CCCN")
          for name in _REDUCTIONS),
        ("carboxylic acid reduction", "[#6:1][CH2:2][OH]>>[#6:1][C:2](=O)O", "CCCO"),
        ("borane carboxylic acid reduction",
         "[CH2;D2;+0;$(C-[#6]):1][OH;D1;+0:2]>>[CH0:1](=[OH0:2])O", "CCCO"),
        *[(_REDUCE, "([#6:1][CH2;D2;+0:2][OH;D1;+0:3]."
           "[N;$(NC(=O)O[CX4]),$([NH0]-@C(=O)-@[CX4]):4])"
           ">>([#6:1][CH0:2](=[OH0:3])O" + arm + ".[*:4])",
           "OCCNC(=O)OC(C)(C)C") for arm in ("C", "CC")],
        *[("LiAlH4 ester reduction", "[#6:1][CH2;D2;+0:2][OH;D1;+0:3]"
           ">>[#6:1][CH0:2](=[OH0:3])O" + arm, "CCCO") for arm in ("C", "CC")],
        ("DIBAL-H nitrile reduction", "[#6:1][CH:2]=O>>[#6:1][CH0:2]#N", "CCC=O"),
        ("Rosenmund reduction", "[#6:1][CH:2]=[O:3]>>[#6:1][C:2](=[O:3])Cl", "CCC=O"),
        *[(name, "[c:1][CH2;D2;+0:2][#6:3]>>[c:1][CH0:2](=O)[#6:3]", "CCCc1ccccc1")
          for name in _DEOXYGENATIONS],
        *[(name, _ALKYL_KETONE, "CCCCC") for name in _DEOXYGENATIONS],
        ("azide reduction", "[CX4:1][NH2:2]>>[C:1][N:2]=[N+]=[N-]", "CCN"),
        ("Luche reduction", "[C:1]=[C:2][CH;!h0:3]([OH;D1;+0:4])[#6:5]>>[C:1]=[C:2][CH0:3](=[OH0:4])[#6:5]", "C=CC(C)O"),
    ],
    "Oxidation": [
        ("Jones primary alcohol oxidation", "[#6:1][C:2](=[O:3])[OH]>>[#6:1][CH2:2][OH:3]", "CCC(=O)O"),
        ("allylic bromination", "[C:1]=[C:2][CX4:3]Br>>[C:1]=[C:2][C:3]", "C=CCBr"),
        ("benzylic bromination", "[c:1][CX4:2]Br>>[c:1][C:2]", "CC(Br)c1ccccc1"),
        ("ketone alpha bromination", "[CX4:1](Br)[C:2](=[O:3])[#6:4]>>[C:1][C:2](=[O:3])[#6:4]", "CC(=O)CBr"),
        ("Hell-Volhard-Zelinsky reaction", "[CX4:1](Br)[C:2](=[O:3])[OH:4]>>[C:1][C:2](=[O:3])[OH:4]", "CC(Br)C(=O)O"),
    ],
    "Addition": [
        ("terminal alkyne hydration", "[CH3:1][C:2](=O)[#6:3]>>[CH:1]#[C:2][#6:3]", "CCC(C)=O"),
        # The internal alkyne carbon loses both H, including bracketed
        # hydrogens carried by an isotope-labelled methylene.
        ("terminal alkyne hydroboration", "[CH:1](=O)[CH2:2][#6:3]>>[CH:1]#[CH0:2][#6:3]", "CCC=O"),
        ("internal alkyne hydration", "[#6:1][C:2](=O)!@[CH2:3][#6:4]>>[#6:1][C:2]#[C:3][#6:4]", "CCC(C)=O"),
        ("terminal alkene hydroboration", "[CH2:1]([OH])[CX4;!H0:2]>>[CH2:1]=[C:2]", "CCCO"),
        ("anti-Markovnikov HBr addition", "[CH2:1](Br)[CX4;!H0:2]>>[CH2:1]=[C:2]", "CCCBr"),
        ("Markovnikov HBr addition", "[CH3:1][CX4:2]Br>>[CH2:1]=[C:2]", "CC(Br)C"),
        ("alkene chlorination", "[CX4:1](Cl)[CX4:2]Cl>>[C:1]=[C:2]", "ClCCCl"),
        ("terminal alkene bromohydrin formation", "[CH2:1](Br)[CX4:2][OH]>>[CH2:1]=[C:2]", "CC(O)CBr"),
        ("epoxide hydrolysis", "[C@;X4:1]([OH])[CX4:2][OH:3]>>[C@@:1]1[C:2][O:3]1", "CC(O)CO"),
        ("double dehydrohalogenation", "[C:1]#[C:2]>>[C:1](Br)[C:2]Br", "CC#CC"),
    ],
    "FGI": [
        # Only an exocyclic methyl or primary C–N bond can be formed by
        # this substitution. Restore H explicitly for isotope-labelled N.
        ("amine alkylation", "[NX3;H1;+0;!$(N[C,S,P]=[O,S]):1]-!@[CX4;H2,H3;+0:2]>>[NH2:1].[C:2]Br", "CCNC"),
        ("amine alkylation", "[NX3;H0;+0;!$(N[C,S,P]=[O,S]):1]-!@[CX4;H2,H3;+0:2]>>[NH:1].[C:2]Br", "CCN1CCCC1"),
        ("reductive amination", "[CH3:1]-[NH;D2;+0:3]-[CX4,c:4]>>[CH2:1]=O.[NH2:3]-[*:4]", "CCNC"),
        ("aryl methyl ether cleavage", "[c:1][OH;D1;+0:2]>>[c:1][OH0:2]C", "Oc1ccccc1"),
        ("beta methoxy elimination", "[C:4](=[O:5])[C:1]=[C:2]>>[C:4](=[O:5])[C:1][C:2]OC", "C=CC(C)=O"),
        ("halide to azide", "[C@;X4;H2,H3:1]N=[N+]=[N-]>>[C@@:1]Br", "CCN=[N+]=[N-]"),
        ("halide to thiol", "[CX4;H2,H3:1][SH]>>[C:1]Br", "CCS"),
        ("halide to primary amine", "[CX4;H2,H3:1][NH2]>>[C:1]Br", "CCN"),
        ("oxime formation", "[CX3:1]=N[OH]>>[C:1]=O", "CC(C)=NO"),
        ("aldehyde to nitrile", "[#6:1][C:2]#N>>[#6:1][CH:2]=O", "CCC#N"),
        ("alcohol mesylation", "[CX4:1][O:2]S(=O)(=O)[CH3]>>[C:1][OH:2]", "CCOS(C)(=O)=O"),
        ("alcohol tosylation", "[CX4:1][O:2]S(=O)(=O)c1ccc([CH3])cc1>>[C:1][OH:2]", "CCOS(=O)(=O)c1ccc(C)cc1"),
    ],
    "Protection": [
        # These are candidate masks only. Stock search separately checks
        # for an actual protected feed or an exact prepared intermediate.
        *[(release, "[NX3;H1,H2;+0;$(N-[CX4,c]);!$(N-[!#6]);!$(N[C,S,P]=[O,S]):1]"
           ">>[N:1]C(=O)O" + arm, "CCNC")
          for release, arm in (("Cbz amine deprotection", "Cc1ccccc1"),
                               ("Boc deprotection", "C(C)(C)C"),
                               ("Fmoc deprotection", "CC1c2ccccc2-c2ccccc21"))],
        ("TMS deprotection", "[CX4:1][O;H1:2]>>[C:1][O:2][Si](C)(C)C", "CCO"),
        ("cyclic acetal protection", "[CH:1]1O[CH2][CH2]O1>>[CH:1]=O", "CC1OCCO1"),
        ("cyclic ketal protection", "[#6:2][C:1]1([#6:3])O[CH2][CH2]O1>>[#6:2][C:1]([#6:3])=O", "CC1(C)OCCO1"),
        ("six-membered acetal protection", "[CH:1]1O[CH2][CH2][CH2]O1>>[CH:1]=O", "CC1OCCCO1"),
        ("TBS alcohol protection", "[CX4:1][O:2][Si]([CH3])([CH3])C([CH3])([CH3])[CH3]>>[C:1][OH:2]", "CCO[Si](C)(C)C(C)(C)C"),
        ("aniline acetylation", "[c:1][NH:2]C(=O)[CH3]>>[c:1][NH2:2]", "CC(=O)Nc1ccccc1"),
        ("acetanilide hydrolysis", "[c:1][NH2:2]>>[c:1][NH:2]C(=O)C", "Nc1ccccc1"),
    ],
}


def _route_rules():
    for family, rows in _inverses.items():
        for name, smarts, _ in rows:
            yield f"Trace back through {name}", smarts, name, family
