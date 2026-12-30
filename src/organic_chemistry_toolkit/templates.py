from rdkit import Chem
from .reactions import _RETRO_TEMPLATES, coupling_library, protection_library, synthesis_library
from .mechanisms import mechanism_library, mechanism_step
from ._disconnections import _route_rules
from ._advanced_cuts import _AROMATIZATION, _ADVANCED_CUTS
from ._families import _families
from ._pericyclic_selectivity import _da_single_end

# The electron-poor carbon between two pyridine-like nitrogens is not
# a generic electrophilic halogenation site. Keep other rings available.
_HALOGENATION_SITE = "[cH;!$(c1[nH0]aaa[nH0]1):1]>>[c:1]"

# Both reactions require condensation at a free alkylamine or arylamine
# site. An amide elsewhere in the partner does not block that site.
_PRIMARY_AMINE_SITE = "[NH2;D1;+0:3]-[CX4,c:4]"
_PRIMARY_CONDENSATION = "[CX3;+0;!$(C(=O)[!#6;!#1]):1]=O." + _PRIMARY_AMINE_SITE

synthesis_library.update(
    {
        # Organometallic chemistry
        "Grignard formation": "[#6:1][Cl,Br,I:2]>>[#6:1][Mg][*:2]",
        "Grignard carboxylation": "[#6:1][Mg][Cl,Br,I]>>[#6:1]C(=O)O",
        "Grignard formaldehyde addition": "[#6:1][Mg][Cl,Br,I]>>[#6:1]CO",
        # Alcohol chemistry
        "alcohol to chloride": "[C@;X4;!H0;+0:1][OH]>>[C@@:1]Cl",
        "alcohol to iodide": "[CX4:1][OH]>>[C:1]I",
        # Nitrile chemistry
        "nitrile hydrolysis": "[C;+0:1]#[N;+0]>>[C:1](=O)O",
        "nitrile partial hydrolysis": "[C;+0:1]#[N;+0:2]>>[C:1](=O)[NH2:2]",
        # Carboxylic acid derivatives
        "methyl ester formation": "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O:3]C",
        "ethyl ester formation": "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O:3]CC",
        "acid chloride to amide": "[C:1](=[O:2])Cl>>[C:1](=[O:2])N",
        "carboxylic acid reduction": "[C:1](=O)[OH]>>[CH2:1]O",
        "ester reduction": "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])!@[OX2:3][#6;!$(C=O):4]>>[CH2:1][OH:2].[OH:3][#6:4]",
        # Alkyne chemistry
        "alkyne complete hydrogenation": "[C:1]#[C:2]>>[C:1][C:2]",
        "alkyne partial hydrogenation": "[C:1]#[C:2]>>[C:1]=[C:2]",
        # Aromatic chemistry
        "aromatic nitration": "[cH:1]>>[c:1][N+](=O)[O-]",
        "aromatic bromination": _HALOGENATION_SITE + "Br",
        "aromatic chlorination": _HALOGENATION_SITE + "Cl",
        "aromatic nitro reduction": "[c:1][N+:2](=O)[O-]>>[c:1][NH2+0:2]",
        "aromatic dehalogenation": "[c:1][Cl,Br,I]>>[cH:1]",
        # Alkene chemistry
        "alkene hydration": "[C:1]=[C:2]>>[C:1](O)[C:2]",
        "alkene hydrohalogenation": "[C:1]=[C:2]>>[C:1](Br)[C:2]",
        # Rearrangements
        "Baeyer-Villiger oxidation": "[#6:1][C:2](=[O:3])[#6:4]>>[#6:1][C:2](=[O:3])O[#6:4]",
    }
)

synthesis_library.update(
    {
        "Lindlar reduction": "[#6:1][C:2]#[C:3][#6:4]>>[#6:1]/[C:2]=[C:3]\\[#6:4]",
        "dissolving metal reduction": "[#6:1][C:2]#[C:3][#6:4]>>[#6:1]/[C:2]=[C:3]/[#6:4]",
        # H counts attached isotopes too. D1 requires only the triple-bond
        # neighbor, so these implicit-H rules cannot also retain a bonded D.
        "terminal alkyne hydration": "[CH;D1:1]#[C:2][#6:3]>>[CH3:1][C:2](=O)[#6:3]",
        "terminal alkyne hydroboration": "[CH;D1:1]#[C:2][#6:3]>>[CH:1](=O)[CH2:2][#6:3]",
        "internal alkyne hydration": "[#6:1][C:2]#[C:3][#6:4]>>[#6:1][C:2](=O)[CH2:3][#6:4]",
        "terminal alkene hydroboration": "[CH2:1]=[C:2]>>[CH2:1](O)[C:2]",
        "anti-Markovnikov HBr addition": "[CH2:1]=[C:2]>>[CH2:1](Br)[C:2]",
        "Markovnikov HBr addition": "[CH2:1]=[C:2]>>[CH3:1][C:2](Br)",
        "reductive ozonolysis": "[C:1]=!@[C:2]>>[C:1]=O.[C:2]=O",
        "alkene chlorination": "[CX3:1]=[CX3:2]>>[C:1](Cl)[C:2]Cl",
        "terminal alkene bromohydrin formation": "[CH2:1]=[C:2]>>[CH2:1](Br)[C:2](O)",
        "double dehydrohalogenation": "[C;H1,H2:1]([Br,Cl])[C;H1,H2:2][Br,Cl]>>[C:1]#[C:2]",
        "allylic bromination": "[C:1]=[C:2][CX4;!H0:3]>>[C:1]=[C:2][C:3]Br",
        "alkene cyclopropanation": "[C:1]=[C:2]>>[C:1]1[C:2]C1",
    }
)

synthesis_library.update(
    {
        "Grignard ethylene oxide addition": "[#6:1][Mg][Cl,Br,I]>>[#6:1]CCO",
        "Grignard acetaldehyde addition": "[#6:1][Mg][Cl,Br,I]>>[#6:1]C(O)C",
        "Grignard acetone addition": "[#6:1][Mg][Cl,Br,I]>>[#6:1]C(O)(C)C",
        "terminal acetylide formation": "[CH;D1:1]#[C:2]>>[C-:1]#[C:2]",
        "acetylide methylation": "[C-,$([CH;D1;+0]);D1:1]#[C;+0:2]>>C[CH0+0:1]#[C:2]",
        "acetylide ethylation": "[C-,$([CH;D1;+0]);D1:1]#[C;+0:2]>>CC[CH0+0:1]#[C:2]",
        "Friedel-Crafts methylation": "[cH:1]>>[c:1]C",
        "Friedel-Crafts ethylation": "[cH:1]>>[c:1]CC",
        "Friedel-Crafts acetylation": "[cH:1]>>[c:1]C(=O)C",
    }
)

synthesis_library.update(
    {
        # Bracketed isotope labels carry explicit H; carbonyl oxygen loses it.
        "PCC primary alcohol oxidation": "[CH2:1][OH:2]>>[CH:1]=[OH0:2]",
        "PCC secondary alcohol oxidation": "[CX4;H1:1][OH:2]>>[C;H0:1]=[OH0:2]",
        "Jones primary alcohol oxidation": "[CH2:1][OH:2]>>[CH0:1](=[OH0:2])O",
        "benzylic oxidation": "[c:1][CX4;!H0]>>[c:1]C(=O)O",
        "NaBH4 aldehyde reduction": "[CH;$(C(=O)[#6]):1]=[O:2]>>[CH2:1][OH:2]",
        "NaBH4 ketone reduction": "[#6:1][C:2](=[O:3])[#6:4]>>[#6:1][CH:2]([OH:3])[#6:4]",
        "LiAlH4 ester reduction": "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])!@[OX2:3][#6;!$(C=O):4]>>[CH2:1][OH:2].[OH:3][#6:4]",
        "LiAlH4 amide reduction": "[CX3;$(C-[#6]):1](=O)[NX3:2]>>[CH2:1][N:2]",
        "LiAlH4 nitrile reduction": synthesis_library["nitrile reduction"],
        "DIBAL-H ester reduction": "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])!@[OX2][#6;!$(C=O)]>>[CH:1]=[O:2]",
        "DIBAL-H nitrile reduction": "[C;+0;$([C][#6]):1]#[N;+0]>>[CH:1]=O",
        "borane carboxylic acid reduction": "[C;$(C-[#6]):1](=[O:2])[OH;D1;+0]>>[CH2:1][OH:2]",
        "imine reduction": "[C:1]=[N:2]>>[C:1][N:2]",
        "Clemmensen reduction": "[#6:1][C:2](=O)[#6:3]>>[#6:1][CH2:2][#6:3]",
        "Wolff-Kishner reduction": "[#6:1][C:2](=O)[#6:3]>>[#6:1][CH2:2][#6:3]",
    }
)

synthesis_library.update(
    {
        "ketone alpha methylation": "[CX4;!H0:1][C:2](=[O:3])[#6:4]>>[C:1](C)[C:2](=[O:3])[#6:4]",
        "ketone alpha ethylation": "[CX4;!H0:1][C:2](=[O:3])[#6:4]>>[C:1](CC)[C:2](=[O:3])[#6:4]",
        "ketone alpha bromination": "[CX4;!H0:1][C:2](=[O:3])[#6:4]>>[C:1](Br)[C:2](=[O:3])[#6:4]",
        # A separately drawn isotope (e.g. D) cannot be silently discarded.
        "aldol dehydration": "[C:1](=[O:2])[CX4;!H0;!D4:3][CX4:4][OH]>>[C:1](=[O:2])[C:3]=[C:4]",
        "beta-keto acid decarboxylation": "[C;$(C(-[#6])-[#6]):1](=[O:2])[CX4:3]C(=O)[OH]>>[C:1](=[O:2])[C:3]",
        "malonic acid derivative decarboxylation": (
            "[C:1](=[O:2])([OH:3])[CX4;+0:4][C:5](=[O:6])[OH:7]"
            ">>[C:1](=[O:2])([OH:3])[C:4].[C:5](=[O:6])=[OH0:7]"
        ),
        "Hell-Volhard-Zelinsky reaction": "[CX4;!H0:1][C:2](=[O:3])[OH:4]>>[C:1](Br)[C:2](=[O:3])[OH:4]",
    }
)

protection_library.update(
    {
        "cyclic acetal protection": "[CH;!$(C(=O)[!#6;!#1]):1]=O>>[CH:1]1OCCO1",
        "cyclic ketal protection": "[#6:1][C:2](=O)[#6:4]>>[#6:1][C:2]1([#6:4])OCCO1",
        "cyclic acetal deprotection": "[CH:1]1OCCO1>>[CH:1]=O",
        "cyclic ketal deprotection": "[#6:1][C:2]1([#6:3])OCCO1>>[#6:1][C:2](=O)[#6:3]",
        "acetyl alcohol protection": "[CX4:1][OH:2]>>[C:1][O:2]C(=O)C",
        "acetyl alcohol deprotection": "[CX4:1][O;D2;+0:2]-!@C(=O)[CH3]>>[C:1][OH:2]",
    }
)

synthesis_library.update(protection_library)

coupling_library.update(
    {
        "Grignard addition to CO2": (
            "[#6:1][Mg;D2;+0][Cl,Br,I;D1;+0].[O;D1;+0:3]=[C;D2;+0:2]=[O;D1;+0:4]"
            ">>[#6:1][C:2](=[O:3])[OH:4]"
        ),
        "acetylide alkylation": (
            "[CH;D1;+0:1]#[C;+0:2].[CX4;H2,H3;!$(C[!#6;!Cl;!Br;!I]);!$(C([Cl,Br,I])[Cl,Br,I]);"
            "!$([CH2][CX4;H0]):3][Br,Cl,I]>>[C:1]([C:3])#[C:2]"
        ),
        "acetylide carbonyl addition": "[CH;D1;+0:1]#[C;+0:2].[CX3;!$(C(=O)[!#6;!#1]):3]=[O:4]>>[C:1]([C:3][OH:4])#[C:2]",
        "enolate alkylation": "[CX4;!H0:1][C:2]=[O:3].[CX4;H2,H3:4]!@[Br,Cl,I,$(OS(=O)(=O)[#6])]>>[C:1]([C:4])[C:2]=[O:3]",
        "malonic ester alkylation": (
            "[C:1](=[O:5])([O:6][#6:7])[CX4;!H0:2][C:3](=[O:8])[O:9][#6:10]."
            "[CX4;H2,H3:4][Br,Cl,I]>>"
            "[C:1](=[O:5])([O:6][#6:7])[C:2]([C:4])[C:3](=[O:8])[O:9][#6:10]"
        ),
        "acetoacetic ester alkylation": (
            "[CH3:1][C:2](=[O:6])[CX4;!H0:3][C:4](=[O:7])[O:8][#6:9]."
            "[CX4;H2,H3:5][Br,Cl,I]>>"
            "[CH3:1][C:2](=[O:6])[C:3]([C:5])[C:4](=[O:7])[O:8][#6:9]"
        ),
        "Wittig reaction": "[CX3;!$(C(=O)[!#6;!#1]):1]=[O:2].[P+:3][C-:4]>>[C:1]=[C+0:4].[P+0:3]=[O:2]",
        "Grignard epoxide opening": "[#6:1][Mg][Cl,Br,I].[C:2]1[C:3][O:4]1>>[#6:1][C:2][C:3][OH:4]",
        "imine formation": _PRIMARY_CONDENSATION + ">>[C:1]=[NH0:3]-[*:4]",
        "reductive amination": _PRIMARY_CONDENSATION + ">>[C:1][NH:3]-[*:4]",
        "Williamson ether synthesis": "[CX4:1][OH:2].[C@;X4;H2,H3:3][Cl,Br,I]>>[C:1][O:2][C@@:3]",
        "Claisen condensation": "[CX4;!H0:1][C:2](=[O:3])O[#6:4].[CH,$(C(=O)[#6]):6](=[O:7])!@O[#6]>>[C:6](=[O:7])[C:1][C:2](=[O:3])O[#6:4]",
    }
)

synthesis_library.update(
    {
        "alcohol benzoylation": "[CX4:1][OH:2]>>[C:1][O:2]C(=O)c1ccccc1",
        "alcohol debenzoylation": "[CX4:1][O:2]C(=O)c1ccccc1>>[C:1][OH:2]",
        "alcohol tosylation": "[CX4:1][OH:2]>>[C:1][O:2]S(=O)(=O)c1ccc(C)cc1",
        "alcohol mesylation": "[CX4:1][OH:2]>>[C:1][O:2]S(=O)(=O)C",
        "sulfonate to bromide": "[C@;X4;!H0;+0:1]OS(=O)(=O)[#6]>>[C@@:1]Br",
        "sulfonate to nitrile": "[C@;X4;!H0;+0:1]OS(=O)(=O)[#6]>>[C@@:1]C#N",
        "epoxide hydrolysis": "[O:3]1[C@:1][C:2]1>>[C@@:1](O)[C:2][OH:3]",
        # Ring closure and the incoming methoxy branch exchange neighbor
        # order, so matching @ tags encode spatial inversion here.
        "epoxide methanol opening": "[C@:1]1[C:2][O:3]1>>[C@:1](OC)[C:2][OH:3]",
        # Keep O then C in the attacked atom's neighbor order; @ -> @@
        # inverts as the new Br replaces the broken C–O bond.
        "epoxide bromide opening": "[O:3]1[C@:1][C:2]1>>[C@@:1](Br)[C:2][OH:3]",
        "epoxide reduction": "[C:1]1[C:2][O:3]1>>[C:1][C:2][OH:3]",
        "alcohol methylation": "[CX4:1][OH:2]>>[C:1][O:2]C",
        "aryl methyl ether cleavage": "[c:1][O:2][CH3]>>[c:1][OH:2]",
    }
)

synthesis_library.update(
    {
        "carboxylic acid to amide": "[C:1](=[O:2])[OH]>>[C:1](=[O:2])N",
        "carboxylic acid to anhydride": "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O:3]C(=O)C",
        "acid chloride to methyl ester": "[C:1](=[O:2])Cl>>[C:1](=[O:2])OC",
        "acid chloride to ethyl ester": "[C:1](=[O:2])Cl>>[C:1](=[O:2])OCC",
        "acid chloride hydrolysis": "[C:1](=[O:2])Cl>>[C:1](=[O:2])O",
        "ester ammonolysis": "[CX3;!$(C(=O)[N,S]);!$(C(=O)(O)O):1](=[O:2])!@[OX2][#6;!$(C=O)]>>[C:1](=[O:2])N",
        "amide dehydration": "[C:1](=O)[NH2:2]>>[C:1]#[NH0:2]",
        "Hofmann rearrangement": "[#6:1]C(=O)[NH2:2]>>[#6:1][NH2:2]",
        "Rosenmund reduction": "[C:1](=[O:2])Cl>>[CH:1]=[O:2]",
        "methyl ester to ethyl ester": "[C:1](=[O:2])O[CH3]>>[C:1](=[O:2])OCC",
        "ethyl ester to methyl ester": "[C:1](=[O:2])O[CH2][CH3]>>[C:1](=[O:2])OC",
    }
)

synthesis_library.update(
    {
        "aromatic sulfonation": "[cH:1]>>[c:1]S(=O)(=O)O",
        "aromatic desulfonation": "[c:1]S(=O)(=O)O>>[cH:1]",
        "aniline diazotization": "[c:1][NH2:2]>>[c:1][N+:2]#N",
        "Sandmeyer chlorination": "[c:1][N+]#N>>[c:1]Cl",
        "Sandmeyer bromination": "[c:1][N+]#N>>[c:1]Br",
        "Sandmeyer cyanation": "[c:1][N+]#N>>[c:1]C#N",
        "diazonium iodination": "[c:1][N+]#N>>[c:1]I",
        "diazonium hydrolysis": "[c:1][N+]#N>>[c:1]O",
        "diazonium reduction": "[c:1][N+]#N>>[cH:1]",
        "Balz-Schiemann reaction": "[c:1][N+]#N>>[c:1]F",
        "aniline acetylation": "[c:1][NH2:2]>>[c:1][NH:2]C(=O)C",
        "acetanilide hydrolysis": "[c:1][NH:2]C(=O)C>>[c:1][NH2:2]",
        "benzylic methyl bromination": "[c:1][CH3:2]>>[c:1][CH2:2]Br",
        "phenol methylation": "[c:1][OH:2]>>[c:1][O:2]C",
    }
)

synthesis_library.update(
    {
        "Wittig methylenation": "[CX3;!$(C(=O)[!#6;!#1]):1]=O>>[C:1]=C",
        "Wittig ethylidenation": "[CX3;!$(C(=O)[!#6;!#1]):1]=O>>[C:1]=CC",
        "cyanohydrin formation": "[CX3;!$(C(=O)[!#6;!#1]):1]=[O:2]>>[C:1]([OH:2])C#N",
        "cyanohydrin hydrolysis": "[CX4:1]([OH:2])[C:3]#N>>[C:1]([OH:2])[C:3](=O)O",
        "oxime formation": "[CX3;!$(C(=O)[!#6;!#1]):1]=O>>[C:1]=NO",
        "hydrazone formation": "[CX3;!$(C(=O)[!#6;!#1]):1]=O>>[C:1]=NN",
        "aldehyde to nitrile": "[CH;$(C(=O)[#6]):1]=O>>[CH0:1]#N",
        "aldehyde methyl addition": "[CH;$(C(=O)[#6]):1]=[O:2]>>[CH:1]([OH:2])C",
        "ketone methyl addition": "[#6:1][C:2](=[O:3])[#6:4]>>[#6:1][C:2]([OH:3])(C)[#6:4]",
        "ketone ethyl addition": "[#6:1][C:2](=[O:3])[#6:4]>>[#6:1][C:2]([OH:3])(CC)[#6:4]",
        "ketone phenyl addition": "[#6:1][C:2](=[O:3])[#6:4]>>[#6:1][C:2]([OH:3])(c1ccccc1)[#6:4]",
    }
)

protection_library.update(
    {
        "THP alcohol protection": "[CX4:1][OH:2]>>[C:1][O:2]C1CCCCO1",
        "benzoyl alcohol protection": "[CX4:1][OH:2]>>[C:1][O:2]C(=O)c1ccccc1",
        "benzoyl alcohol deprotection": "[CX4:1][O:2]C(=O)c1ccccc1>>[C:1][OH:2]",
        "Cbz amine protection": "[NX3;H1,H2;+0;!$(N[C,S,P]=[O,S]);!$(N[!#6]):1]>>[N:1]C(=O)OCc1ccccc1",
        "Cbz amine deprotection": "[NX3;H0,H1;+0:1](!@C(=O)O[CH2]c1[cH][cH][cH][cH][cH]1)[#6:2]>>[N:1][#6:2]",
        "benzyl ester protection": "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O:3]Cc1ccccc1",
        "benzyl ester deprotection": "[C:1](=[O:2])[O:3]Cc1ccccc1>>[C:1](=[O:2])[OH:3]",
    }
)

synthesis_library.update(protection_library)

reaction_conditions = {
    "alcohol benzoylation": "Benzoyl chloride, pyridine",
    "alcohol tosylation": "TsCl, pyridine",
    "alcohol mesylation": "MsCl, triethylamine",
    "TBS alcohol protection": "TBSCl, imidazole, DMF",
    "TBS deprotection": "TBAF, THF",
    "Boc amine protection": "Boc2O, base",
    "Boc deprotection": "TFA or HCl",
    "cyclic acetal protection": "Ethylene glycol, catalytic acid",
    "cyclic acetal deprotection": "Dilute aqueous acid",
    "cyclic ketal protection": "Ethylene glycol, catalytic acid",
    "cyclic ketal deprotection": "Dilute aqueous acid",
    "PCC primary alcohol oxidation": "PCC, CH2Cl2",
    "PCC secondary alcohol oxidation": "PCC, CH2Cl2",
    "Jones primary alcohol oxidation": "CrO3, H2SO4, acetone/H2O",
    "benzylic oxidation": "KMnO4, H2O, heat (then H3O+)",
    "NaBH4 aldehyde reduction": "NaBH4, MeOH or EtOH",
    "NaBH4 ketone reduction": "NaBH4, MeOH or EtOH",
    "LiAlH4 ester reduction": "1. LiAlH4, dry ether; 2. aqueous workup",
    "LiAlH4 amide reduction": "1. LiAlH4, dry THF; 2. aqueous workup",
    "LiAlH4 nitrile reduction": "1. LiAlH4, dry ether; 2. aqueous workup",
    "DIBAL-H ester reduction": "1. DIBAL-H, -78 °C; 2. aqueous workup",
    "DIBAL-H nitrile reduction": "1. DIBAL-H; 2. aqueous workup",
    "Clemmensen reduction": "Zn(Hg), conc. HCl, heat",
    "Wolff-Kishner reduction": "NH2NH2, KOH, ethylene glycol, heat",
    "Lindlar reduction": "H2, Lindlar catalyst",
    "dissolving metal reduction": "Na, liquid NH3",
    "terminal alkene hydroboration": "1. BH3-THF; 2. H2O2, NaOH",
    "reductive ozonolysis": "1. O3; 2. Zn/H2O or DMS",
    "aromatic nitration": "HNO3, H2SO4",
    "aromatic bromination": "Br2, FeBr3 for arenes; furan site comparison only under mild Br2 without FeBr3",
    "aromatic chlorination": "Cl2, FeCl3",
    "aromatic sulfonation": "SO3, H2SO4",
    "aniline diazotization": "NaNO2, HCl, 0-5 °C",
    "Sandmeyer cyanation": "CuCN",
    "Sandmeyer chlorination": "CuCl",
    "Sandmeyer bromination": "CuBr",
    "Balz-Schiemann reaction": "HBF4, heat",
    "Wittig methylenation": "Ph3P=CH2",
    "Grignard formation": "Mg, dry ether",
    "benzylic methyl bromination": "NBS, light or radical initiator",
    "Rosenmund reduction": "H2, poisoned Pd/BaSO4",
    "Suzuki coupling": "Pd(PPh3)4, base (e.g. K2CO3)",
    "Hofmann rearrangement": "Br2, NaOH, H2O",
    "esterification": "ROH, catalytic H2SO4 (Fischer) or DCC",
    "amide formation": "EDC/DCC or SOCl2 activation, amine",
    "reductive amination": "RNH2, catalytic acid, NaBH3CN or NaBH(OAc)3",
    "imine formation": "RNH2, catalytic acid (remove H2O)",
    "Williamson ether synthesis": "Form alkoxide or phenoxide, then displace a methyl or primary halide or alkyl sulfonate (SN2)",
    "Grignard addition": "1. RMgX, dry ether/THF; 2. H3O+ workup",
    "Grignard epoxide opening": "1. RMgX, dry ether/THF; 2. H3O+ workup",
    "Grignard carboxylation": "1. CO2 (dry ice); 2. H3O+",
    "Grignard addition to CO2": "1. Stock CO2 in dry ether; 2. H3O+ workup",
    "aldol addition": "NaOH or LDA, low temperature",
    "aldol dehydration": "NaOH, heat (or catalytic acid, heat)",
    "Michael addition": "Base (e.g. NaOEt/EtOH) or catalytic amine",
    "Claisen condensation": "1. NaOEt, EtOH; 2. H3O+ workup",
    "Diels-Alder": "Heat (thermal [4+2] cycloaddition)",
    "Wittig reaction": "Ph3P=CHR, THF",
    "acetylide alkylation": "Deprotonate a neutral terminal alkyne first or supply the acetylide; then a methyl or unhindered primary halide",
    "acetylide carbonyl addition": "Prepare or supply the acetylide. Add an aldehyde or ketone, then protonate the alkoxide.",
    "halide to alcohol": "NaOH or H2O (SN2)",
    "halide to nitrile": "NaCN or KCN, DMSO/DMF (SN2)",
    "alcohol to bromide": "PBr3; backside displacement at nontertiary carbon",
    "alcohol to chloride": "SOCl2, pyridine; backside displacement at nontertiary carbon",
    "alcohol to iodide": "PI3 (or TsCl then NaI)",
    "dehydrohalogenation": "Strong base (NaOEt or KOtBu), heat",
    "alcohol dehydration": "H2SO4 or H3PO4, heat",
    "alkene hydrogenation": "H2, Pd/C or PtO2",
    "bromination": "Br2, CH2Cl2 (or CCl4)",
    "alkene chlorination": "Cl2, CH2Cl2",
    "epoxidation": "mCPBA, CH2Cl2",
    "dihydroxylation": "OsO4, NMO (or cold KMnO4, OH-)",
    "alkene hydration": "H2O, catalytic H2SO4",
    "alkene hydrohalogenation": "HBr (Markovnikov)",
    "acid chloride formation": "SOCl2 (or (COCl)2, cat. DMF)",
    "acid chloride to amide": "NH3 (2 equiv)",
    "ester hydrolysis": "NaOH, H2O, heat (then H3O+) or H3O+, heat",
    "amide hydrolysis": "H3O+, heat (or NaOH, H2O, heat)",
    "nitrile hydrolysis": "H3O+, heat (or NaOH, H2O, heat then H+)",
    "Baeyer-Villiger oxidation": "mCPBA or CF3CO3H",
    "aromatic nitro reduction": "Fe or Sn, HCl (or H2, Pd/C)",
    "epoxide bromide opening": "HBr",
    "epoxide methanol opening": "MeOH, catalytic H2SO4",
    "epoxide reduction": "1. LiAlH4, THF; 2. H2O",
    "Hell-Volhard-Zelinsky reaction": "1. Br2, PBr3; 2. H2O",
    "ketone alpha bromination": "Br2, catalytic H+ or AcOH",
}

_PROTIC_GROUPS = {
    "alcohol": "[CX4][OH]",
    "phenol": "[OX2H]c",
    "carboxylic acid": "C(=O)[OH]",
    "amine (N-H)": "[NX3;+0;!H0;!$(NC=O)]",
    "thiol": "[SX2H]",
}

_ACID_SENSITIVE_GROUPS = {
    "acid-sensitive cyclic ketal/acetal": "[#6]1OCCO1",
    "acid-sensitive THP ether": "[CX4]O[CH]1CCCCO1",
    "acid-sensitive Boc group": "[NX3]C(=O)OC(C)(C)C",
    "acid-sensitive TBS ether": "[OX2][Si](C)(C)C(C)(C)C",
}

_LAH_COMPETITORS = {
    "nitrile": "C#N", "amide": "C(=O)N", "acyl halide": "C(=O)[Cl,Br]",
    "reducible alkyl bromide or iodide": "[CX4;H1,H2,H3][Br,I]",
}
_FRIEDEL_CRAFTS_BLOCKS = {
    "pyridine-like ring nitrogen (binds Lewis acid)": "[nH0;+0;X2]",
    "electron-poor cationic azaarene": "[n+]",
    "multiple deactivating halides on one ring": (
        "[$(c1([F,Cl,Br,I])c([F,Cl,Br,I])cccc1),"
        "$(c1([F,Cl,Br,I])cc([F,Cl,Br,I])ccc1),$(c1([F,Cl,Br,I])ccc([F,Cl,Br,I])cc1)]"
    ),
    "strongly deactivating nitro group": "[c][N+](=O)[O-]",
    "deactivating cyano group": "[c]C#N",
    "deactivating sulfonic acid": "[c]S(=O)(=O)[OH]",
    "deactivating aryl carbonyl": "[c][CX3](=O)",
    "deactivating trihalomethyl": "[c][CX4]([F,Cl,Br])([F,Cl,Br])[F,Cl,Br]",
    "unprotected aniline (complexes Lewis acid)": "[c][NX3;+0;!$(NC=O)]",
}

reaction_restrictions = {
    **{name: {"oxidation-sensitive hydrazine": "[NH,NH2][NH2]"}
       for name in ("aromatic bromination", "aromatic chlorination", "aromatic iodination",
                    "aromatic nitration", "aniline diazotization")},
    "LiAlH4 ester reduction": {
        **_LAH_COMPETITORS, "acid": "C(=O)[OH]",
        "aldehyde": "[CX3H1](=O)[#6]",
        "ketone": "[#6][CX3](=O)[#6]",
    },
    "LiAlH4 amide reduction": {
        "aldehyde": "[CX3H1](=O)[#6]",
        "ketone": "[#6][CX3](=O)[#6]",
        "ester": "[CX3;!$(C(=O)O[CX3]=O)](=O)[OX2][#6]",
    },
    "LiAlH4 nitrile reduction": {
        "aldehyde": "[CX3H1](=O)[#6]",
        "ketone": "[#6][CX3](=O)[#6]",
        "ester": "[CX3;!$(C(=O)O[CX3]=O)](=O)[OX2][#6]",
    },
    "DIBAL-H ester reduction": {
        "aldehyde": "[CX3H1](=O)[#6]",
        "ketone": "[#6][CX3](=O)[#6]",
    },
    "Grignard formation": {
        **_PROTIC_GROUPS,
        "aldehyde": "[CX3H1](=O)[#6]",
        "ketone": "[#6][CX3](=O)[#6]",
    },
    "Grignard formaldehyde addition": _PROTIC_GROUPS,
    "Grignard ethylene oxide addition": _PROTIC_GROUPS,
    "Grignard acetaldehyde addition": _PROTIC_GROUPS,
    "Grignard acetone addition": _PROTIC_GROUPS,
    "Grignard carboxylation": _PROTIC_GROUPS,
    "Grignard addition to CO2": _PROTIC_GROUPS,
    "Grignard addition": _PROTIC_GROUPS,
    "Grignard epoxide opening": _PROTIC_GROUPS,
    "terminal acetylide formation": {
        "alcohol": "[CX4][OH]",
        "phenol": "[OX2H]c",
        "carboxylic acid": "C(=O)[OH]",
        "thiol": "[SX2H]",
    },
    "acetylide alkylation": {"carboxylic acid": "C(=O)[OH]"},
    "acetylide carbonyl addition": {**_PROTIC_GROUPS, "amide N-H": "[NX3;!H0]C=O"},
    "Williamson ether synthesis": {"competing carboxylic acid": "C(=O)[OH]"},
    "enolate alkylation": {"carboxylic acid": "C(=O)[OH]"},
    "malonic ester alkylation": {"carboxylic acid": "C(=O)[OH]"},
    "acetoacetic ester alkylation": {"carboxylic acid": "C(=O)[OH]"},
    "Clemmensen reduction": _ACID_SENSITIVE_GROUPS,
    "Jones primary alcohol oxidation": _ACID_SENSITIVE_GROUPS,
    "nitrile hydrolysis": _ACID_SENSITIVE_GROUPS,
    "alcohol dehydration": {**_ACID_SENSITIVE_GROUPS, "water-sensitive acyl halide": "C(=O)[Cl,Br]"},
    "acid chloride formation": {"unprotected alcohol susceptible to chlorination or lactonization": "[CX4][OH]"},
    "Friedel-Crafts methylation": _FRIEDEL_CRAFTS_BLOCKS,
    "Friedel-Crafts ethylation": _FRIEDEL_CRAFTS_BLOCKS,
    "Friedel-Crafts acetylation": _FRIEDEL_CRAFTS_BLOCKS,
}

reaction_stereochemistry = {
    "alcohol to chloride": (
        "SOCl2 with pyridine: spatial inversion at the reacting carbon. Reassign CIP priorities. "
        "For ionization or rearrangement, use the HCl reagent profile instead."
    ),
    "alkene hydrogenation": "Syn addition (cis from the same face)",
        "Lindlar reduction": "Syn addition giving a Z alkene for internal alkynes. A terminal CH2 has no E/Z label.",
    "dissolving metal reduction": "Anti addition giving (E)-alkene",
    "epoxidation": "Syn stereospecific oxygen transfer. Defined alkene geometry gives stereochemical products; unspecified two-center geometry is not guessed.",
    "dihydroxylation": "Syn dihydroxylation (OsO4). Defined alkene geometry gives stereochemical products; unspecified two-center geometry is not guessed.",
    "bromination": "Anti addition. Defined alkene geometry gives stereochemical products; unspecified two-center geometry is not guessed.",
    "alkene chlorination": "Anti addition via chloronium ion. Defined alkene geometry gives stereochemical products; unspecified two-center geometry is not guessed.",
    "terminal alkene hydroboration": "Syn addition of H and BH2",
    "alkene cyclopropanation": "Syn stereospecific carbene addition",
    "epoxide bromide opening": "Backside attack inverts the attacked carbon; the other carbon retains its geometry.",
    "Diels-Alder": "Concerted syn [4+2] cycloaddition (endo favored)",
    "terminal alkene isomerization": "E and Z candidates; no stereochemical preference assigned.",
    "halide to alcohol": "Inversion of configuration under SN2 conditions",
    "halide to nitrile": "Inversion of configuration under SN2 conditions",
    "alcohol to bromide": "Bromide displaces the activated alcohol with inversion.",
    "sulfonate to bromide": "Inversion of configuration (SN2)",
    "sulfonate to nitrile": "Inversion of configuration (SN2)",
    "Williamson ether synthesis": "Inversion at alkyl halide carbon (SN2)",
}

reaction_selectivity_notes = {
    "aromatic nitration": "Guided by ring substituent directing effects (o/p vs meta)",
    "aromatic bromination": "Guided by ring substituent directing effects (o/p vs meta)",
    "aromatic chlorination": "Guided by ring substituent directing effects (o/p vs meta)",
    "aromatic sulfonation": "Guided by ring substituent directing effects (o/p vs meta)",
    "Friedel-Crafts methylation": "Guided by ring substituent directing effects (o/p vs meta)",
    "Friedel-Crafts ethylation": "Guided by ring substituent directing effects (o/p vs meta)",
    "Friedel-Crafts acetylation": "Guided by ring substituent directing effects (o/p vs meta)",
    "alkene hydration": "Markovnikov regioselectivity favors more substituted carbon",
    "alkene hydrohalogenation": "Markovnikov regioselectivity favors more substituted carbon",
    "dehydrohalogenation": "Zaitsev rule favors more substituted alkene (unless bulky base)",
    "alcohol dehydration": "Zaitsev rule favors more substituted alkene",
    "Baeyer-Villiger oxidation": "Ketones: 3° > 2° ≈ aryl > 1° > Me. Vinyl ketone migrations and aryl aldehyde acid/formate pathways are unranked. Check competing alkene epoxidation.",
    "Friedel-Crafts acetylation": "A single branched alkyl group on benzene favors para acetylation over crowded ortho sites.",
    "ketone alpha bromination": "Acidic conditions favor the more substituted alpha carbon",
    "epoxide bromide opening": (
        "Bromide can attack either carbon of the protonated epoxide. Steric access and developing "
        "positive charge can favor different sites, so substitution alone does not establish a major product."
    ),
    "epoxide methanol opening": "Acidic methanolysis favors nucleophilic attack at the more substituted epoxide carbon",
    "epoxide reduction": "Hydride (LiAlH4) attacks the less substituted epoxide carbon (SN2)",
}


# Structural scope and conditions live beside the new rules. The same registry
# drives single steps, sequence replay, compatibility checks and graph search.
def _extend_transformations():
    def add(name, rule, conditions):
        library = coupling_library if "." in rule.split(">>")[0] else synthesis_library
        library[name] = rule
        reaction_conditions[name] = conditions

    for group, fragment, conditions in (
        ("azide", "N=[N+]=[N-]", "NaN3; substitution model"),
        ("methyl ether", "OC", "NaOMe; substitution branch"),
        ("ethyl ether", "OCC", "NaOEt; substitution branch"),
        ("acetate", "OC(=O)C", "Acetate displacement"),
        ("thiol", "S", "NaSH; substitution branch"),
        ("methyl sulfide", "SC", "Sodium methanethiolate; SN2"),
        ("phenyl sulfide", "Sc1ccccc1", "Sodium thiophenolate; SN2"),
    ):
        name = "halide to " + group
        guard = ";!$(C[!#6;!Cl;!Br;!I]);!$(C([Cl,Br,I])[Cl,Br,I]);!$([CH2][CX4;H0])" if group.endswith("sulfide") else ""
        add(name, f"[C@;X4;!H0;+0{guard}:1][Cl,Br,I]>>[C@@:1]" + fragment, conditions)
        reaction_stereochemistry[name] = "Backside displacement inverts a defined tetrahedral center."
        reaction_selectivity_notes[name] = (
            "Methyl and primary sites are most accessible; secondary sites can compete with elimination."
        )
        sulfonate = "sulfonate to " + group
        guard = ";!$([CH2][CX4;H0])" if group.endswith("sulfide") else ""
        add(sulfonate, f"[C@;X4;!H0;+0{guard}:1]OS(=O)(=O)[#6]>>[C@@:1]" + fragment, conditions)
        reaction_stereochemistry[sulfonate] = reaction_stereochemistry[name]
        reaction_selectivity_notes[sulfonate] = reaction_selectivity_notes[name]
    add("halide to tert-butyl ether", "[CH3,CH2;X4;+0;!$(C[!#6;!Br;!I]);!$([CH2][CX4;H0,H1]):1][Br,I]>>[C:1]OC(C)(C)C",
        "KOtBu in tert-butanol; methyl or unhindered primary bromides and iodides. E2 can compete.")
    reaction_selectivity_notes["halide to tert-butyl ether"] = (
        "Backside attack by tert-butoxide forms an ether. A methyl halide has no beta carbon for E2.")
    add(*_AROMATIZATION)
    add("alcohol acylation with acid chloride",
        "[CX4:1][OH:2].[#6:3][C:4](=[O:5])Cl>>[C:1][O:2][C:4](=[O:5])[#6:3]",
        "Acid chloride and alcohol with a base to trap HCl")
    add("sulfonate to alcohol", "[C@;X4;!H0;+0:1]OS(=O)(=O)[#6]>>[C@@:1]O", "Hydroxide, carbon attack")
    add("sulfonate elimination", "[CX4;!H0:1][CX4:2]OS(=O)(=O)[#6]>>[C:1]=[C:2]", "Base, E2")
    add("TMS deprotection", "[CX4:1][O:2][Si]([CH3])([CH3])[CH3]>>[C:1][OH:2]", "Fluoride then workup")
    add(
        "six-membered acetal protection",
        "[CH;$(C([#6])=O):1]=O>>[CH:1]1OCCCO1",
        "1,3-Propanediol, catalytic acid",
    )
    add("six-membered acetal deprotection", "[CH:1]1O[CH2][CH2][CH2]O1>>[CH:1]=O", "Aqueous acid")
    # The single-input masks supply glycol implicitly. Keep explicit partners
    # separate so both oxygens and every methylene can be traced to stock.
    for glycol, chain in (("ethylene glycol", "[CH2:3][CH2:4]"),
                          ("1,3-propanediol", "[CH2:3][CH2:4][CH2:5]")):
        name = f"aldehyde protection with {glycol}"
        materials = f"[CH;$(C([#6])=O):1]=O.[OH:2]{chain}[OH:6]"
        ring = f"[CH:1]1[O:2]{chain}[O:6]1"
        add(name, materials + ">>" + ring, "Catalytic acid, remove water; check acid-sensitive groups")
        _RETRO_TEMPLATES.append((
            f"Disconnect acetal to aldehyde and {glycol}",
            ring + f">>[CH:1]=O.[OH:2]{chain}[OH:6]", name, "Protection",
        ))
    add(
        "six-membered ketal deprotection",
        "[CX4;$(C([#6])[#6]):1]1O[CH2][CH2][CH2]O1>>[C:1]=O",
        "Aqueous acid",
    )
    add(
        "imine hydrolysis",
        "[CX3;!$(C-[!#6]):1]=!@[NX2:2][#6:3]>>[C:1]=O.[NH2:2][#6:3]",
        "Aqueous acid; neutral workup",
    )
    add(
        "enamine hydrolysis",
        "[CX3:1]=[CX3:2]!@[NX3;!$(NC=O):3]([#6:4])[#6:5]>>[C:1][C:2]=O.[NH:3]([#6:4])[#6:5]",
        "Aqueous acid; neutral workup",
    )
    add(
        "tertiary alcohol bromination",
        "[C@;X4;H0;$(C([#6])([#6])([#6])O):1][OH]>>[C:1]Br",
        "HBr; unrearranged substitution branch",
    )
    reaction_stereochemistry["tertiary alcohol bromination"] = (
        "Planar carbocation; capture face unspecified."
    )
    add(
        "secondary alcohol bromination",
        "[C@;X4;H1;$(C([#6])([#6])O):1][OH]>>[C:1]Br",
        "This HBr substitution path is direct. Check competing elimination and rearrangement.",
    )
    reaction_stereochemistry["secondary alcohol bromination"] = (
        "SN1 and SN2 can compete; configuration at the reacting center is unspecified."
    )
    add(
        "terminal alkyne hydrobromination",
        "[C:1](#[CH;D1:2])[#6:3]>>[C:1](Br)(=[CH2:2])[#6:3]",
        "One equivalent HBr, no peroxide; Markovnikov model. Excess HBr can add again.",
    )
    add(
        "internal alkyne hydrobromination",
        "[C:1](#[C:2][#6:3])[#6:4]>>[C:1](Br)(=[CH:2][#6:3])[#6:4]",
        "One equivalent HBr without peroxides; regioisomers are not ranked against each other.",
    )
    add(
        "terminal alkyne hydrochlorination",
        "[CH;D1:1]#[C:2][#6:3]>>[CH2:1]=[C:2](Cl)[#6:3]",
        "One equivalent HCl; Markovnikov model",
    )
    add(
        "terminal alkyne oxidative cleavage",
        "[CH;D1:1]#[C:2][#6:3]>>O=[CH0:1]=O.O=[C:2](O)[#6:3]",
        "Oxidative cleavage then acidic workup",
    )
    add(
        "alkene ethoxy addition",
        "[CX3:1]=[CX3:2]>>[C:1](OCC)[C:2]",
        "Ethanol, catalytic acid; rearrangements unresolved",
    )
    add(
        "alkene bromothiolation",
        "[CX3:1]=[CX3:2]>>[C:1](SCC)[C:2]Br",
        "Bromonium opening by ethanethiol; anti addition",
    )
    reaction_stereochemistry["alkene bromothiolation"] = "Anti addition across a defined alkene."
    add(
        "mixed anhydride formation",
        "[#6:1][C:2](=[O:3])Cl.[O-:4][C:5](=[O:6])[#6:7]>>[#6:1][C:2](=[O:3])[O+0:4][C:5](=[O:6])[#6:7]",
        "Acid chloride and carboxylate",
    )
    add(
        "anhydride condensation",
        "[#6:1][C:2](=[O:3])[OH].[OH:4][C:5](=[O:6])[#6:7]>>[#6:1][C:2](=[O:3])[O:4][C:5](=[O:6])[#6:7]",
        "Formal dehydration; supply the same acid twice for a symmetric anhydride",
    )
    add(
        "transesterification",
        "[#6:1][C:2](=[O:3])!@O[CX4,c].[OH:4][CX4:5]>>[#6:1][C:2](=[O:3])[O:4][C:5]",
        "Alcohol exchange or lactone opening; acid or alkoxide catalysis, equilibrium unresolved",
    )
    add(
        "ammonium carboxylate formation",
        "[C:1](=[O:5])[OH:2].[NH2;!$(NC=O):3][CX4:4]>>[C:1](=[O:5])[OH0-:2].[NH3+:3][C:4]",
        "Carboxylic acid and primary alkylamine without an activating agent",
    )
    add(
        "beta methoxy elimination",
        "[C:4](=[O:5])[CX4;!H0:1][CX4:2]O[CH3]>>[C:4](=[O:5])[C:1]=[C:2]",
        "Formal E1cb elimination to a conjugated carbonyl; E/Z unresolved",
    )
    add(
        "intramolecular alkene hydroarylation",
        "[cH:1]:[c:2][CH2:3][CH2:4][CH2:5][CH:6]=[CH2:7]>>[c:1]1:[c:2][CH2:3][CH2:4][CH2:5][CH:6]1[CH3:7]",
        "Acid-promoted six-membered ring closure; rearrangements unresolved",
    )
    add(
        "Friedel-Crafts acylation",
        "[cH:1].[#6:2][C:3](=[O:4])Cl>>[c:1][C:3](=[O:4])[#6:2]",
        "Acyl chloride and Lewis acid; check ring activation",
    )
    for group, fragment in (("isopropyl", "C(C)C"), ("sec-butyl", "C(C)CC"),
                            ("cyclopentyl", "C1CCCC1"), ("cyclohexyl", "C1CCCCC1")):
        add(
            f"Friedel-Crafts {group}ation",
            "[cH:1]>>[c:1]" + fragment,
            f"{group.capitalize()} chloride, Lewis acid; rearrangement and polyalkylation possible",
        )
    for name in (
        "Friedel-Crafts isopropylation",
        "Friedel-Crafts sec-butylation",
        "Friedel-Crafts cyclopentylation",
        "Friedel-Crafts cyclohexylation",
        "Friedel-Crafts acylation",
    ):
        reaction_restrictions[name] = _FRIEDEL_CRAFTS_BLOCKS.copy()
    add(
        "mixed cyclic ketal hydrolysis",
        "[CX4;$(C([#6])[#6]):1](!@[OX2][CX4])@[OX2:3]>>([C:1]=O.[OH:3])",
        "Aqueous acid; ring opening",
    )
    add(
        "spiroketal hydrolysis",
        "[OX2:1]@[CX4;R2;$(C([#6])[#6]);!$(C1O~*~*~O1);!$(C1O~*~*~*~O1):2]@[OX2:3]>>([OH:1].[C:2]=O.[OH:3])",
        "Aqueous acid; open both rings",
    )
    reaction_stereochemistry["epoxide hydrolysis"] = (
        "Backside opening: inversion at attack, retention at the other carbon."
    )
    reaction_stereochemistry["halohydrin closure"] = (
        "Backside displacement; defined cis pairs on small rings cannot close."
    )
    for metal, reagent in (("Grignard", "[Mg][Br,Cl,I]"), ("organolithium", "[Li]")):
        name = metal + " nitrile addition"
        add(
            name,
            "[#6:1][C:2]#N.[#6:3]" + reagent + ">>[#6:1][C:2](=O)[#6:3]",
            "Addition to nitrile, then hydrolysis of the imine salt to a ketone",
        )
        reaction_restrictions[name] = _PROTIC_GROUPS.copy()
    for group, leaving in (("acid chloride", "Cl"), ("anhydride", "O[C](=O)[#6]")):
        name = group + " Grignard acyl substitution"
        add(
            name,
            "[#6:1][C:2](=[O:3])!@" + leaving + ".[#6:4][Mg][Br,Cl,I]>>[#6:1][C:2](=[O:3])[#6:4]",
            "Formal intermediate only; excess Grignard adds again",
        )
        reaction_restrictions[name] = _PROTIC_GROUPS.copy()
        name = group + " Gilman acylation"
        add(
            name,
            "[#6:1][C:2](=[O:3])!@" + leaving + ".[#6:4][Cu-][#6]>>[#6:1][C:2](=[O:3])[#6:4]",
            "Diorganocuprate acyl substitution; use a symmetric cuprate",
        )
        reaction_restrictions[name] = _PROTIC_GROUPS.copy()
    for group, leaving in (("acid chloride", "Cl"), ("ester", "O[CX4]")):
        # Match the ester inverse: carboxylates and formates only. Do not
        # treat a carbonate or carbamate as a simple ester, even when a
        # different ester on the same molecule is eligible for substitution.
        acyl = "[C;X3;+0;$(C-[#6]),$([CH]):1]" if group == "ester" else "[C:1]"
        add(
            group + " aminolysis",
            acyl + "(=[O:2])!@" + leaving + ".[NX3;+0;H1,H2;!$(NC=O):3]>>[C:1](=[O:2])[N:3]",
            "Primary or secondary amine; neutral workup",
        )
    add(
        "azide reduction",
        "[CX4:1][N:2]=[N+]=[N-]>>[C:1][NH2:2]",
        "Formal organic azide reduction to primary amine",
    )
    add("LiAlH4 aldehyde reduction", "[CH;$(C(=O)[#6]):1]=[O:2]>>[CH2:1][OH:2]", "LiAlH4 then workup")
    add(
        "Jones aldehyde oxidation",
        "[CH;$(C(=O)[#6]):1]=[O:2]>>[C:1](=[O:2])O",
        "Aqueous chromium(VI); aldehyde hydrate oxidation",
    )
    add("alkene bromohydrin formation", "[CX3:1]=[CX3:2]>>[C:1](O)[C:2]Br", "Br2 in water")
    reaction_selectivity_notes["alkene bromohydrin formation"] = (
        "Water preferentially opens the bromonium ion at the more substituted site."
    )
    reaction_stereochemistry["alkene bromohydrin formation"] = (
        "Anti opening; relative geometry follows the starting alkene."
    )

    reaction_restrictions["PCC secondary alcohol oxidation"] = {
        "competing primary alcohol (protect first)": "[CH2;X4][OH]"
    }
    reaction_restrictions["Jones secondary alcohol oxidation"] = {
        **_ACID_SENSITIVE_GROUPS,
        "competing primary alcohol": "[CH2;X4][OH]",
    }
    reaction_restrictions["permanganate secondary alcohol oxidation"] = {
        "competing primary alcohol": "[CH2;X4][OH]"
    }
    reaction_selectivity_notes["Wittig methylenation"] = (
        "When an aldehyde competes, this model targets it first. Protect the aldehyde to methylenate a ketone."
    )
    reaction_selectivity_notes["Wittig reaction"] = (
        "Aldehydes generally react before ketones. Supported aldehyde/ylide pairs give E and Z "
        "candidates. The unspecified drawing is for connectivity replay, not a third isomer."
    )
    add(
        "tertiary halide solvolysis",
        "[CX4;H0:1]([#6:2])([#6:3])([#6:4])[Br,Cl,I]>>[C:1]([#6:2])([#6:3])([#6:4])O",
        "Aqueous solvolysis; elimination and rearrangements can compete",
    )
    add("bridged epoxide bromide rearrangement",
        "[C;R:1]12([CX4;!R:10])[O:2][CH:3]1[CH2:4][CH:5]1[CH2:6][CH:7]2"
        "[C:8]1([CX4;!R:9])[CX4;!R:11]>>"
        "[C:1]12([C:10])[CH:3]([OH:2])[CH2:4][CH:5]([CH2:6]1)"
        "[C:8]([C:9])([C:11])[CH:7]2Br",
        "HBr; pinane-like epoxide with unspecified core stereo. Methylene bridge migration "
        "and bromide capture after ionization; connectivity only.")
    add("secondary halide water capture",
        "[C@H;X4;!R:1]([Cl,Br,I])([#6:3])[CH;X4;!R:2]([#6:4])[#6:5]>>"
        "[CH:1](O)([#6:3])[C:2]([#6:4])[#6:5]",
        "Direct aqueous capture competing with a neighboring hydride shift; face unresolved.")
    for solvent, trap in (("water", "O"), ("methanol", "OC"), ("ethanol", "OCC")):
        # Explicit H counts on both carbons make the net migration auditable.
        add(f"{solvent} hydride shift capture",
            f"[C@H;X4;!R:1]([Cl,Br,I])([#6:3])[C@H;X4;!R:2]([#6:4])[#6:5]>>"
            f"[CH2:1]([#6:3])[C;H0:2]({trap})([#6:4])[#6:5]",
            f"Ionization, adjacent tertiary C–H migration, {solvent} capture; competition possible")
        if solvent != "water":
            add(f"{solvent} cyclic alpha-haloether capture",
                f"[CX4:3]@[OX2:2]@[C@H;X4;r5,r6:1]([Cl,Br])[CX4:4]>>[C:3][O:2][CH:1]({trap})[C:4]",
                f"Five- or six-membered cyclic alpha-haloether; {solvent} traps an oxocarbenium ion. "
                "No anomer ratio assigned.")
            add(f"{solvent} solvolysis",
                f"[C@;X4;H0,H1;!R;!$(C[!#6;!Cl;!Br;!I]);!$(C([Cl,Br,I])[Cl,Br,I]):1][Cl,Br,I]>>[C:1]{trap}",
                f"Secondary or tertiary acyclic halide, {solvent}; elimination can compete")
            add(f"{solvent} allylic substitution",
                f"[CH2:1]([Cl,Br,I])[CX3:2]=[CX3:3]>>[CH2:1]({trap})[C:2]=[C:3]",
                f"Primary allylic halide, direct {solvent} capture; no site preference assigned")
            add(f"{solvent} allylic transposition",
                f"[CH2:1]([Cl,Br,I])[CX3:2]=[CX3:3]>>[CH2:1]=[C:2][C:3]{trap}",
                f"Allylic ionization, remote {solvent} capture")
    for halogen in ("Cl", "Br"):
        add(f"H{halogen} addition with hydride shift",
            f"[CH;!R:1](=[CH2,$([CH]-[CX4]);!R:2])[C@H;X4;!R:3]([#6:4])[#6:5]>>"
            f"[CH2:1]([C:2])[C;H0:3]({halogen})([#6:4])[#6:5]",
            f"Polar H{halogen} addition; 1,2 hydride migration before capture. Direct capture can compete.")
        add(f"H{halogen} addition with methyl shift",
            f"[CH;!R:1](=[CH2:2])[C@;H0;X4;!R:3]([CH3:4])([#6:5])[#6:6]>>"
            f"[CH:1]([CH3:2])([CH3:4])[C;H0:3]({halogen})([#6:5])[#6:6]",
            f"Polar H{halogen} addition; 1,2 methyl migration before capture. Other migrations unresolved.")
        add(f"conjugated diene 1,4 H{halogen} addition",
            f"[CX3:1]=[CX3:2]-[CX3:3]=[CX3:4]>>[C:1]-[C:2]=[C:3]-[C:4]{halogen}",
            f"One equivalent H{halogen}; allylic capture, no kinetic or equilibrium ratio")
    add("alkene hydration with hydride shift",
        "[CH;!R:1](=[CH2:2])[C@H;X4;!R:3]([CH3:4])[CX4;!R:5]>>"
        "[CH2:1]([CH3:2])[C;H0:3](O)([CH3:4])[*:5]",
        "Acid hydration; 1,2 hydride migration before water capture. Direct capture can compete.")
    add("alkene hydration with methyl shift",
        "[CX3:1]=[CH:2][CX4;H0:3]([CH3:4])([#6:5])[#6:6]>>[C:1][CH:2]([CH3:4])[C:3](O)([#6:5])[#6:6]",
        "Acid hydration; methyl migrates to a secondary cation before water capture")
    add("alkene hydration with ethyl shift",
        "[CH2:1]=[CH:2][CX4;H0;!R:3]([CH2:4][CH3:7])([CX4:5])[CX4:6]"
        ">>[CH3:1][CH:2]([CH2:4][CH3:7])[C:3](O)([*:5])[*:6]",
        "Acid hydration; 1,2 ethyl migration to a secondary cation before water capture")
    add("alkene methoxymercuration",
        "[CX3:1]=[CX3:2]>>[C:1](OC)[C:2]",
        "Hg(OAc)2 in methanol then NaBH4; stereochemistry unresolved")
    add("SNAr cyanation",
        "[$(c1ccc([N+](=O)[O-])cc1),$(c1ccccc1[N+](=O)[O-]):1][F,Cl,Br]>>[c:1]C#N",
        "Addition-elimination at a halogen ortho or para to nitro; competing sites unresolved")
    add("pyrrole bromination",
        "[$([cH]1ccc[nH]1),$([cH]1cc[nH]c1):1]>>[c:1]Br",
        "Formal monobromination of an NH pyrrole. Other sites and repeated substitution may compete.")
    add("ketal hydrolysis with conjugation",
        "[#6:1][C:2]1(O[CH2][CH2]O1)[CX4;!H0:3][CX3:4]=[CX3:5]>>"
        "[#6:1][C:2](=O)[C:3]=[C:4][C:5]",
        "Acidic ethylene ketal cleavage followed by alkene migration to a conjugated enone. "
        "Net connectivity only; the initial ketone may also be present.")
    for medium, mode in (("basic", "syn"), ("acidic", "anti")):
        name = f"{medium} Peterson elimination"
        add(name, "[#6:1][CH;!R:2]([Si]([CH3])([CH3])[CH3])[CH;!R:3]([OH])[#6:4]>>"
            "[#6:1][CH:2]=[CH:3][#6:4]",
            f"{medium.capitalize()} conditions; acyclic beta-hydroxytrimethylsilanes only.")
        reaction_stereochemistry[name] = (
            f"Concerted {mode} elimination model. Both starting centres must be specified to assign E/Z.")
    add("enone conjugate hydride reduction",
        "[#6:1][C:2](=[O:3])[CH:4]=[CH:5][#6:6]>>[#6:1][C:2](=[O:3])[CH2:4][CH2:5][#6:6]",
        "Possible 1,4 reduction of a beta-monosubstituted enone, then protonation. "
        "The saturated ketone can undergo further reduction.")
    # Restrict the ring to one phenyl system bearing an alkoxy donor.
    # A directly attached carbonyl is allowed only at a reduced site.
    reduced = "cH,$(c-C(=O)[#6])"
    vinyl = "cH,$(c-[CX4]),$(c-O-[CX4])"
    add("alkoxybenzene Birch reduction",
        f"[{reduced}:1]1:[$(c-O-[CX4]):2]:[{vinyl}:3]:[{reduced}:4]:[{vinyl}:5]:[{vinyl}:6]:1"
        ">>[C:1]1-[C:2]=[C:3]-[C:4]-[C:5]=[C:6]-1",
        "Birch model with a proton donor: alkoxy stays on a double bond. "
        "Formal diene candidates only; competing carbonyl reduction and workup are unresolved.")
    # Both adjacent donor-bearing sites stay sp2. Include saturated ring
    # annulation; exclude other ring substituents and benzylic heteroatoms.
    alkyl_site = "$(c-[CX4;!$(C-[!#6;!#1])])"
    add("ortho-dialkylbenzene Birch reduction",
        f"[cH:1]1:[{alkyl_site}:2]:[{alkyl_site}:3]:[cH:4]:[cH:5]:[cH:6]:1"
        ">>[C:1]1-[C:2]=[C:3]-[C:4]-[C:5]=[C:6]-1",
        "Na in liquid NH3 with an alcohol proton donor. Formal 1,4-diene; "
        "both alkyl-bearing sites remain unsaturated. Other reductions are not assessed.")
    for size in (5, 6):
        chain = "".join(f"[CX4;!R:{i}]" for i in range(3, size))
        product_chain = "".join(f"[C:{i}]" for i in range(3, size))
        add(f"{size}-membered endo bromoetherification",
            f"[OH:1]{chain}[CH;!R:7]=[C;H0;!R:2]([#6:8])[#6:9]>>"
            f"[O:1]1{product_chain}[CH:7](Br)[C:2]1([#6:8])[#6:9]",
            "Tethered alcohol opens the bromonium ion at the more substituted end. "
            "Connectivity only; external capture and other ring sizes can compete.")
        chain = "".join(f"[CH2;!R:{i}]" for i in range(3, size + 1))
        add(f"{size}-membered bromoetherification",
            f"[OH:1]{chain}[CH;!R:2]=[CH2:7]>>[O:1]1{chain.replace(';!R', '')}[CH:2]1[CH2:7]Br",
            "Bromonium opening by the tethered alcohol; external bromide can compete")
        tether = "".join(f"[CH2;!R:{i}]" for i in range(3, size))
        add(f"{size}-membered epoxyalkene cyclization",
            f"[O:1]1[CX4;H0:2]([#6:8])([#6:9])[CH:7]1{tether}[CH:10]=[CX3;H0:11]([#6:12])[#6:13]>>"
            f"[OH:1][CH:7]([C:2]1([#6:8])[#6:9]){tether.replace(';!R', '')}[C;H0:10]1=[C:11]([#6:12])[#6:13]",
            "Protonated epoxide opening by a tethered alkene then elimination; competing water capture")
    for kind, start, end in (("primary", "CH2", "CH"), ("secondary", "CH", "C;H0")):
        add(f"hypochlorite {kind} alcohol oxidation",
            f"[{start};X4:1][OH:2]>>[{end}:1]=[OH0:2]",
            "Buffered hypochlorite, cold; primary alcohols can overoxidize")
    for reagent, halogen in (("HCl", "Cl"), ("HI", "I")):
        name = reagent + " addition"
        add(
            name,
            f"[CX3:1]=[CX3:2]>>[C:1]({halogen})[C:2]",
            reagent + "; ionic addition, no rearrangement model",
        )
        reaction_selectivity_notes[name] = reaction_selectivity_notes["alkene hydration"]
    synthesis_library["anti-Markovnikov HBr addition"] = (
        "[CX3;H1,H2:1]=[CX3;!H2,$([CH2]=[CH2]):2]>>[C:1](Br)[C:2]"
    )
    add("alternative radical HBr addition",
        "[CX3;H0,H1;!$(C-[!#6]);!$(C-[c,CX3,CX2]):1]=[CH2:2]>>[C:1](Br)[CH3:2]",
        "HBr/peroxide; competing orientation via a primary radical on a terminal alkene.")
    add(
        "internal alkene hydroboration",
        "[CH:1]=[CX3;H0,H1:2]>>[C:1](O)[C:2]",
        "Hydroboration followed by oxidation",
    )
    for name in ("anti-Markovnikov HBr addition", "internal alkene hydroboration"):
        reaction_selectivity_notes[name] = (
            "Less substituted site preferred; equal substitution can give alternatives."
        )
    reaction_stereochemistry["anti-Markovnikov HBr addition"] = (
        "Radical addition; new configurations unspecified."
    )
    reaction_stereochemistry["internal alkene hydroboration"] = (
        "Syn addition; relative configuration only for defined geometry."
    )
    cleavage = "[CX3;!$(C=[C]=*);!$(C-[!#6]):1]=[CX3;!$(C=[C]=*);!$(C-[!#6]):2]>>([C:1]=O.[C:2]=O)"
    synthesis_library["reductive ozonolysis"] = cleavage
    add(
        "oxidative alkene cleavage",
        cleavage,
        "Hot permanganate, acid workup; ketone, acid or CO2 by substitution",
    )
    for name in ("reductive ozonolysis", "oxidative alkene cleavage"):
        reaction_selectivity_notes[name] = (
            "One double bond per step. Ring bonds open within one product; acyclic cleavage retains both fragments."
        )
    add(
        "Wittig isopropylidenation",
        "[CX3;!$(C(=O)[!#6;!#1]):1]=O>>[C:1]=C(C)C",
        "Isopropylidene triphenylphosphorane model",
    )
    add(
        "Wittig ylide formation",
        "[CX4;!H0:1][Br,I]>>[C-:1][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
        "Triphenylphosphine then base; secondary substrates can eliminate",
    )
    add(
        "Luche reduction",
        "[C:1]=[C:2][C:3](=[O:4])[#6:5]>>[C:1]=[C:2][CH:3]([OH:4])[#6:5]",
        "CeCl3 / NaBH4; 1,2 reduction",
    )
    add(
        "conjugate methyl addition",
        "[C:1]=[C:2][C:3](=[O:4])[#6:5]>>C[C:1][C:2][C:3](=[O:4])[#6:5]",
        "Methylcuprate; enone 1,4 addition",
    )
    add(
        "delta lactonization",
        "[OH:1][CX4:2][CX4:3][CX4:4][CX4:5][C:6](=[O:7])[OH]>>[O:1]1[C:2][C:3][C:4][C:5][C:6]1=[O:7]",
        "Acid-catalysed six-membered lactone formation",
    )
    for size, n in (("four", 3), ("five", 4)):
        chain = "".join(f"[CH2:{i}]" for i in range(3, 3 + n))
        add(
            size + "-membered enolate closure",
            f"[C:1](=[O:9])[CX4;!H0:2]{chain}[Cl,Br,I]>>[C:1](=[O:9])[C:2]1{chain}1",
            "Enolate intramolecular substitution; primary tether",
        )
    for r in ("Jones", "permanganate"):
        add(
            r + " secondary alcohol oxidation",
            synthesis_library["PCC secondary alcohol oxidation"],
            r + " oxidation to ketone; other oxidizable groups not considered",
        )
    add(
        "permanganate primary alcohol oxidation",
        synthesis_library["Jones primary alcohol oxidation"],
        "Permanganate oxidation, acid workup",
    )
    add(
        "borane nitrile reduction",
        synthesis_library["LiAlH4 nitrile reduction"],
        "Borane reduction and workup",
    )
    for r in ("LiAlH4", "borane", "DIBAL-H"):
        add(
            r + " ketone reduction",
            synthesis_library["NaBH4 ketone reduction"],
            r + " reduction and workup" + ("; slow in exercise model" if r == "borane" else ""),
        )
    add(
        "LiAlH4 acid chloride reduction",
        "[#6:1][C:2](=[O:3])Cl>>[#6:1][CH2:2][OH:3]",
        "LiAlH4; aqueous workup",
    )
    add(
        "DIBAL-H acid chloride reduction",
        "[#6:1][C:2](=[O:3])Cl>>[#6:1][CH:2]=[O:3]",
        "Controlled partial reduction model; further reduction possible",
    )
    add(
        "cuprate methyl substitution",
        "[CX4;H2,H3,$([CH][C]=C):1][Br,I]>>[C:1]C",
        "Methylcuprate; primary or allylic substitution model",
    )
    add("benzylic bromination", "[c:1][CX4;!H0:2]>>[c:1][C:2]Br", "Benzylic radical bromination")
    add(
        "benzhydryl acetylide substitution",
        "[CH;D1:1]#[C:2].[c:3][CH:4]([Br,I])[c:5]>>[C:1]([CH:4]([c:3])[c:5])#[C:2]",
        "Formal diarylmethyl substitution; steric and ionization effects unresolved",
    )
    add(
        "epoxide methyl opening",
        "[O:3]1[C@:1][C:2]1>>[C@@:1](C)[C:2][OH:3]",
        "Methylcuprate then protonation; backside attack",
    )
    reaction_restrictions["epoxide methyl opening"] = _PROTIC_GROUPS.copy()
    coupling_library["Grignard epoxide opening"] = (
        "[#6:1][Mg][Cl,Br,I].[O:4]1[C@:2][C:3]1>>[C@@:2]([#6:1])[C:3][OH:4]"
    )
    for n in ("epoxide methyl opening", "Grignard epoxide opening"):
        reaction_stereochemistry[n] = "Inversion at the attacked epoxide carbon, retention at the other."
        reaction_selectivity_notes[n] = "The less substituted epoxide carbon is preferred."
    add(
        "ester Grignard acyl substitution",
        "[#6:1][C:2](=[O:3])!@[OX2][CX4].[#6:4][Mg][Br,Cl,I]>>[#6:1][C:2](=[O:3])[#6:4]",
        "Formal ketone intermediate only; follow with Grignard addition using the same partner",
    )
    reaction_restrictions["ester Grignard acyl substitution"] = reaction_restrictions[
        "Grignard addition"
    ].copy()
    add(
        "lactone Grignard acyl substitution",
        "[#6:1][C:2](=[O:3])@[OX2:5][CX4:6].[#6:4][Mg][Br,Cl,I]"
        ">>([#6:1][C:2](=[O:3])[#6:4].[O-:5][C:6])",
        "Ring-opened keto alkoxide; counterion omitted. Add the same partner again, then protonate.",
    )
    add(
        "lactone alcoholysis",
        "[#6:1][C:2](=[O:3])@[O:6][CX4:7].[OH:4][CX4:5]>>"
        "([#6:1][C:2](=[O:3])[O:4][C:5].[OH:6][C:7])",
        "Alcohol opens a lactone at the acyl carbon; neutral product, equilibrium unresolved.",
    )
    # Neither the ester nor its incoming nucleophile can carry an intact
    # acid chloride through these conditions. Check both inputs before replay.
    for name in ("ester aminolysis", "ester ammonolysis", "transesterification",
                 "methyl ester to ethyl ester", "ethyl ester to methyl ester",
                 "lactone alcoholysis"):
        reaction_restrictions[name] = {"competing acid chloride": "[CX3](=O)Cl"}
    add(
        "ester enolate acylation",
        "[CX4;!H0:1][C:2](=[O:3])O[#6:4].[#6:5][C:6](=[O:7])Cl>>"
        "[#6:5][C:6](=[O:7])[C:1][C:2](=[O:3])O[#6:4]",
        "Preformed ester enolate and acid chloride; C-acylation branch only.",
    )
    from . import _enol_ether
    from . import _salt_joins
    for name, rule in _salt_joins._RULES.items():
        add(name, rule, "Preformed sodium or potassium salt; primary or methyl displacement in dry aprotic medium.")
        reaction_selectivity_notes[name] = _salt_joins._WARNING
    add(_enol_ether._NAME, _enol_ether._RULE, _enol_ether._CONDITIONS)
    reaction_selectivity_notes[_enol_ether._NAME] = _enol_ether._WARNING
    reaction_stereochemistry[_enol_ether._NAME] = "The reacting alpha carbon becomes planar. E/Z is unassigned."
    for name in ("enolate alkylation", "ester enolate acylation", "aldol addition"):
        reaction_stereochemistry[name] = (
            "The reacting alpha carbon becomes planar. No preference between enolate faces is inferred."
        )
    reaction_stereochemistry["aldol addition"] += (
        " Syn/anti compares the alpha substituent with beta OH. A drawing without these tags "
        "represents unspecified configuration, not another stereoisomer."
    )
    reaction_stereochemistry["aldol dehydration"] = (
        "Where the new non-ring double bond permits E/Z, both are candidates. "
        "The unspecified drawing supports replay without a geometry requirement."
    )
    for name, partner, group in (
        ("internal epoxide cyanation", "", "C#N"),
        ("internal azide epoxide opening", "", "N=[N+]=[N-]"),
        ("internal primary amine epoxide opening", ".[NH2:4][CX4:5]", "[NH:4][C:5]"),
    ):
        # Explicit opposite parity requests RDKit inversion at the attacked
        # carbon; the other carbon retains its C–O bond and configuration.
        add(name, "[O:1]1[C@;H1:2][CX4;H1,H0:3]1" + partner + ">>[OH:1][C:3][C@@:2]" + group,
            "Internal epoxide; backside attack at secondary carbon, then protonation.")
        reaction_stereochemistry[name] = "Inversion at the attacked site. No regioselectivity assigned."
    add(
        "beta-diketone enamine formation",
        "[#6:1][C:2](=O)[CH2:3][C:4](=[O:5])[#6:6].[NH2:7][CX4:8]>>"
        "[#6:1][C:2]([NH:7][C:8])=[CH:3][C:4](=[O:5])[#6:6]",
        "Primary alkylamine condensation with a 1,3-diketone; conjugated enaminone branch.",
    )
    add(
        "photochemical alkyne 2+2",
        "[C:1]#[C:2].[CX3:3]=[CX3:4]>>[C:1]1=[C:2][C:3][C:4]1",
        "Light; formal alkyne and alkene cycloaddition to a cyclobutene, no facial preference.",
    )
    radical = "[C;X3;v3;+0:1]-[CX4:2]-[CX4:3]-[CX4:4]-[CH:5]=[CH2:6]"
    for mode, product in (
        ("5-exo", "[C+0:1]1[C:2][C:3][C:4][CH:5]1[CH3:6]"),
        ("6-endo", "[C+0:1]1[C:2][C:3][C:4][CH2:5][CH2:6]1"),
    ):
        add(f"{mode} radical cyclization", radical + ">>" + product,
            "Supplied neutral carbon radical with terminal alkene, then H-atom capture. "
            "Connectivity only; compare both ring sizes without assigning preference.")
    add(
        "tethered diazo cyclopropanation",
        "[CX3:1](=[N+]=[N-])[C:2](=[O:3])[CX4:4][CX4:5][CX3:6]=[CH2:7]>>"
        "[C:1]12[C:2](=[O:3])[C:4][C:5][C:6]1[CH2:7]2",
        "Metal-mediated diazoketone cyclization onto a tethered terminal alkene. "
        "Net connectivity after nitrogen loss; no facial prediction.",
    )
    add(
        "acyl Stille coupling",
        "[#6:1][C:2](=[O:3])Cl.[CX3:4][Sn]([CH3])([CH3])[CH3]>>[#6:1][C:2](=[O:3])[C:4]",
        "Pd; acid chloride and vinyltrimethylstannane. Retain alkene geometry; no transfer ratios.",
    )
    add(
        "phthalide formation",
        "[OH:1][CX4:2][c:3][c:4][C:5](=[O:6])[OH]>>[O:1]1[C:2][c:3][c:4][C:5]1=[O:6]",
        "Lactonization of an ortho-hydroxyalkyl aromatic acid.",
    )
    add(
        "Curtius rearrangement",
        "[#6:1][C:2](=[O:3])[N:4]=[N+]=[N-]>>[#6:1][N:4]=[C:2]=[O:3]",
        "Thermal acyl azide rearrangement; stop at the isocyanate before trapping or hydrolysis.",
    )
    add(
        "Beckmann rearrangement",
        "[#6:1][CX3:2](=[NX2:3][OH,$(OS(=O)(=O)[#6])])[#6:4]>>[#6:1][NH:3][C:2](=O)[#6:4]",
        "Activated ketoxime followed by hydrolysis. Assumes no prior oxime isomerization or fragmentation.",
    )
    reaction_stereochemistry["Beckmann rearrangement"] = (
        "The group opposite the leaving oxygen migrates to nitrogen. Both orientations are considered "
        "if C=N geometry is unspecified."
    )
    add(
        "pinacol rearrangement",
        "[#6:1][CX4;!$(C(O)[!#6]):2]([OH:3])[CX4;H0,H1;!$(C(O)[!#6]):4][OH]"
        ">>[#6:1][C:4][C:2]=[O:3]",
        "Acidic vicinal diol rearrangement. Carbon shifts only; hydride shifts, competing elimination "
        "and migration preferences are not predicted.",
    )
    reaction_restrictions["lactone Grignard acyl substitution"] = reaction_restrictions[
        "Grignard addition"
    ].copy()
    add(
        "enamine formation",
        "[CX4;!H0:1][CX3;!$(C(=O)[!#6;!#1]):2]=O.[NH;!$(NC=O):4]([#6:5])[#6:6]>>[C:1]=[C:2][N:4]([#6:5])[#6:6]",
        "Secondary amine condensation, or primary alkylamine with a beta-diketone; water removal",
    )
    add(
        "amine alkylation",
        "[NX3;+0;H1,H2;!$(NC=O):1].[CX4;H2,H3:2][Cl,Br,I]>>[N:1][C:2]",
        "Primary alkyl halide substitution; repeated alkylation possible",
    )
    add(
        "bridged amine Hofmann opening",
        "[CH3:1][N;R2:2]([CX4:3])[CX4:4][CX4;!H0:5]>>([CH3:1][N:2](C)[C:3].[C:4]=[C:5])",
        "Exhaustive methylation and elimination; bridged tertiary amines",
    )
    add(
        "dimethylamine Hofmann elimination",
        "[CH3]N([CH3])[CX4:1][CX4;!H0:2]>>[C:1]=[C:2]",
        "Exhaustive methylation and elimination",
    )
    add(
        "conjugated diene 1,4 bromination",
        "[C:1]=[C:2][C:3]=[C:4]>>Br[C:1][C:2]=[C:3][C:4]Br",
        "Bromine; 1,4 branch only",
    )
    add(
        "conjugated triene 1,6 bromination",
        "[C:1]=[C:2][C:3]=[C:4][C:5]=[C:6]>>Br[C:1][C:2]=[C:3][C:4]=[C:5][C:6]Br",
        "Bromine; formal 1,6 branch, not a selectivity prediction",
    )
    add(
        "halide to primary amine",
        "[CX4;!H0:1][Br,Cl,I]>>[C:1]N",
        "Formal substitution via azide and reduction; competing elimination not evaluated",
    )
    add(
        "halide to dimethylamine", "[CX4;!H0:1][Br,Cl,I]>>[C:1]N(C)C", "Dimethylamine substitution model"
    )
    add(
        "alkene chlorohydrin formation",
        "[C:1]=[C:2]>>[C:1](O)[C:2]Cl",
        "Aqueous chlorine; anti addition",
    )
    add(
        "alkene chloromethoxylation",
        "[C:1]=[C:2]>>[C:1](OC)[C:2]Cl",
        "Chlorination in methanol; anti addition",
    )
    add(
        "alkene bromomethoxylation",
        "[CX3:1]=[CX3:2]>>[C:1](OC)[C:2]Br",
        "Bromination in methanol; anti addition",
    )
    for n in ("alkene chlorohydrin formation", "alkene chloromethoxylation", "alkene bromomethoxylation"):
        reaction_selectivity_notes[n] = (
            "Oxygen preferentially bonds at the more substituted alkene carbon."
        )
        reaction_stereochemistry[n] = "Anti addition across a defined double bond."
    add(
        "halohydrin closure",
        "[OH:1][CX4:2][C@;X4;!H0:3][Cl,Br,I]>>[O:1]1[C:2][C@@:3]1",
        "Base-promoted intramolecular substitution",
    )
    add(
        "alkyl halide reduction",
        "[CX4:1][Br,I,Cl]>>[C:1]",
        "Formal dehalogenation; substitution and elimination can compete",
    )
    add(
        "cyclic glycol cleavage",
        "[OH:1][CX4:2]@[CX4:3][OH:4]>>([O:1]=[C:2].[C:3]=[O:4])",
        "Periodate; vicinal diol ring opening",
    )


_extend_transformations()


def _cleavage_products(intermediate, reactant, oxidative):
    """Resolve the two mapped ends before splitting fragments; preserve repeated products."""
    product = Chem.RWMol(intermediate)
    for atom in list(product.GetAtoms()):
        if not atom.HasProp("old_mapno") or atom.GetIntProp("old_mapno") not in (1, 2):
            continue
        h = reactant.GetAtomWithIdx(atom.GetIntProp("react_atom_idx")).GetTotalNumHs()
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        if oxidative and h:
            oxygen = product.AddAtom(Chem.Atom(8))
            product.AddBond(
                atom.GetIdx(), oxygen, Chem.BondType.DOUBLE if h == 2 else Chem.BondType.SINGLE
            )
    return Chem.GetMolFrags(product.GetMol(), asMols=True, sanitizeFrags=False)


def _course_templates():
    def add(name, smarts, conditions, scope=""):
        lib = coupling_library if "." in smarts.split(">>")[0] else synthesis_library
        lib[name] = smarts
        reaction_conditions[name] = conditions
        if scope:
            reaction_selectivity_notes[name] = scope

    from ._exam_carbonyl import _register
    _register(add)
    from ._exam_transformations import _register as register_exam
    register_exam(add)
    # Parenthesized disconnected patterns match two sites of ONE reactant.
    for stage, rule, conditions in (
        ("addition", "([CX4;!H0:1]-[C:2]=[O:3].[C:4]=[O:5])>>[C:1]([C:2]=[O:3])[C:4][OH:5]",
         "Base (matching alkoxide in alcohol for ester adducts); stop at the reversible aldol adduct."),
        ("condensation", "([CH2,CH3:1]-[C:2]=[O:3].[C:4]=O)>>[C:1]([C:2]=[O:3])=[C:4]",
         "Base (matching alkoxide in alcohol for ester adducts); includes conjugative dehydration."),
    ):
        name = "intramolecular aldol " + stage
        synthesis_library[name] = rule
        reaction_conditions[name] = conditions
        reaction_selectivity_notes[name] = (
            "Open-chain carbonyls, selected fused or spiro closures and activated Michael adducts. "
            "Compare five- or six-membered closures; no major isomer assigned. "
            "For ester-bearing adducts assume nonhydrolytic conditions instead of aqueous base.")
        reaction_stereochemistry[name] = "Enolization erases donor configuration; no face assigned."
    add(
        "Sonogashira coupling",
        "[c:1][Br,I].[CH;D1:2]#[C:3]>>[c:1]-[C:2]#[C:3]",
        "Pd, base; terminal alkyne + aryl halide",
    )
    add(
        "Negishi coupling",
        "[c:1][Br,I].[#6:2][Zn][Cl,Br,I]>>[c:1]-[#6:2]",
        "Pd or Ni; organozinc halide partner",
    )
    add(
        "Stille coupling",
        "[c:1][Br,I].[#6:2][Sn]([CH3])([CH3])[CH3]>>[c:1]-[#6:2]",
        "Pd; formal R–SnMe3 transfer to aryl bromide/iodide or vinyl transfer to acid chloride",
        "Models R transfer, not transfer ratios.",
    )
    add("Kumada coupling", "[c:1][Br,I].[#6:2][Mg][Cl,Br,I]>>[c:1]-[#6:2]", "Ni or Pd; Grignard partner")
    add(
        "Heck coupling",
        "[c:1][Br,I].[CH2:2]=[CH:3][#6:4]>>[c:1]/[CH:2]=[CH:3]/[#6:4]",
        "Pd, base; linear E branch",
        "Terminal alkene model only. Branched and Z paths not ranked.",
    )
    add(
        "organolithium addition",
        "[CX3;!$(C(=O)[!#6;!#1]):1]=[O:2].[#6:3][Li]>>[C:1]([OH:2])[#6:3]",
        "Covalent R–Li input; carbonyl addition and protonation",
    )
    add(
        "aza-Michael addition",
        "[CX3:1]=[CX3:2]-[CX3:3](=[O:4])[#6,O:5].[NX3;H1,H2;+0:6]>>[N:6][C:1][C:2][C:3](=[O:4])[*:5]",
        "Free primary or secondary alkylamine with one enone, or secondary alkylamine with an alkyl acrylate; proton transfer",
        "One beta addition. No facial ranking or repeated addition. Check competing carbonyl attack.",
    )
    add(
        "Gilman conjugate addition",
        "[C:1]=[C:2]-[C:3](=[O:4])[#6:5].[#6:6][Cu-]([#6])>>[#6:6][C:1][C:2][C:3](=[O:4])[#6:5]",
        "R2Cu− (omit counterion), then protonation",
        "Formal 1,4 pathway for enones; use a symmetric cuprate.",
    )
    add(
        "Gilman substitution",
        "[CX4;H2,H3:1][Br,I].[#6:2][Cu-][#6]>>[C:1][#6:2]",
        "Symmetric R2Cu−; primary or methyl electrophile, or formal aryl Br/I cross-coupling with a symmetric methyl or primary dialkylcuprate",
    )
    add(
        "organolithium formation",
        "[#6:1][Br,I]>>[#6:1][Li]",
        "Formal halogen–lithium exchange; simplified scope",
    )
    for n in (
        "organolithium addition",
        "Gilman conjugate addition",
        "Gilman substitution",
        "Kumada coupling",
        "Negishi coupling",
    ):
        reaction_restrictions[n] = _PROTIC_GROUPS.copy()
    reaction_restrictions["organolithium formation"] = dict(
        reaction_restrictions["Grignard formation"], ester="[C](=O)O[#6]", nitrile="C#N"
    )
    add(
        "Claisen rearrangement",
        "[C:1]=[C:2][O:3]!@[CX4:4][C:5]=[C:6]>>[C:6]([C:1][C:2]=[O:3])[C:5]=[C:4]",
        "Thermal [3,3]; allyl vinyl ether",
        "Compare chair transition states. Use enumerate_faces for supported non-ring CH=CH geometries.",
    )
    add(
        "Cope rearrangement",
        "[C:1]=[C:2][CX4:3]!@[CX4:4][C:5]=[C:6]>>[C:3]=[C:2][C:1][C:6][C:5]=[C:4]",
        "Thermal [3,3]; acyclic central bond or cis arylvinylcyclopropane before rearomatization",
        "Connectivity only. Degenerate products are suppressed.",
    )
    for count in (4, 6):
        atoms = [f"[CX3;!R:{j}]" for j in range(1, count + 1)]
        polyene = "".join(("=" if i % 2 else "") + a for i, a in enumerate(atoms))
        ring = "[C:1]1" + "".join(("=" if i % 2 else "") + f"[C:{i}]" for i in range(2, count + 1)) + "1"
        for mode in ("thermal", "photochemical"):
            name = f"{mode} {count}pi closure"
            motion = "conrotatory" if (mode == "thermal") == (count == 4) else "disrotatory"
            add(
                name,
                polyene + ">>" + ring,
                mode.capitalize() + " electrocyclization",
                motion.capitalize() + "; geometry must allow terminal overlap.",
            )
            reaction_stereochemistry[name] = (
                motion.capitalize() + " for defined terminal geometry. Both rotation senses considered."
            )
        add(
            f"{count}pi ring opening",
            ring + ">>" + polyene.replace("X3;!R", ""),
            "Thermal electrocyclic opening" if count == 4 else "Electrocyclic opening; consult pericyclic_rules for motion",
            "Both conrotatory senses for defined 3,4-disubstituted cyclobutenes; otherwise connectivity."
            if count == 4 else "Connectivity only; E/Z depends on geometry and mode.",
        )
    reaction_stereochemistry["4pi ring opening"] = (
        "Thermal model: cis 3,4-substituents give E,Z or Z,E; trans gives E,E or Z,Z. No preference assigned."
    )
    add(
        "photochemical 2+2",
        "[C:1]=[C:2].[C:3]=[C:4]>>[C:1]1[C:2][C:3][C:4]1",
        "Light; formal cyclobutane formation, or cyclobutene with an alkyne supplied first",
        "Connectivity only. Excited-state and stepwise pathways can differ.",
    )
    add(
        "radical bromination",
        "[CX4;!H0;!$(C-[!#6]):1]>>[C:1]Br",
        "Radical chain substitution; hydrocarbon sites only",
        "Simple alkanes: equivalent hydrogens × illustrative Br rates (1:82:1600). No resonance ranking.",
    )
    add(
        "radical chlorination",
        "[CX4;!H0;!$(C-[!#6]):1]>>[C:1]Cl",
        "Radical chain substitution; hydrocarbon sites only",
        "Simple alkanes: equivalent hydrogens × illustrative Cl rates (1:3.8:5). No resonance ranking.",
    )
    add(
        "Fmoc amine protection",
        "[N;H1,H2;+0;!$(NC=O):1]>>[N:1]C(=O)OCC1c2ccccc2-c2ccccc21",
        "Fmoc carbamate formation",
    )
    add("Fmoc deprotection", "[N:1]C(=O)OCC1c2ccccc2-c2ccccc21>>[N:1]", "Base-labile carbamate removal")
    for n in ("Fmoc amine protection", "Fmoc deprotection"):
        protection_library[n] = synthesis_library[n]
    new_retro = [
        (
            "Aryl alkyne from terminal alkyne",
            "[c:1]-[C:2]#[C:3]>>[c:1]Br.[CH:2]#[C:3]",
            "Sonogashira coupling",
            "C–C",
        ),
        (
            "Aryl alkene via Heck",
            "[c:1]-[CH:2]=[CH:3][#6:4]>>[c:1]Br.[CH2:2]=[CH:3][#6:4]",
            "Heck coupling",
            "C–C",
        ),
        ("C–C via organozinc", "[c:1]-!@[#6:2]>>[c:1]Br.[#6:2][Zn]Cl", "Negishi coupling", "C–C"),
        (
            "Alcohol via organolithium",
            "[C:1]([OH:2])-!@[#6:3]>>[C:1]=[OH0:2].[#6:3][Li]",
            "organolithium addition",
            "C–C",
        ),
        (
            "Unsaturated carbonyl via Claisen",
            "[O:1]=[C:2][C:3]!@[C:4][C:5]=[C:6]>>[C:3]=[C:2][O:1][C:6][C:5]=[C:4]",
            "Claisen rearrangement",
            "Pericyclic",
        ),
    ]
    _RETRO_TEMPLATES.extend(t for t in new_retro if t not in _RETRO_TEMPLATES)
    reaction_selectivity_notes["Diels-Alder"] = (
        "For agreeing ether donors and a single activated alkene, the enriched diene end "
        "pairs preferentially with the beta carbon. No general endo preference assigned."
    )
    reaction_stereochemistry["Diels-Alder"] = (
        "Suprafacial on both partners: preserve defined relative geometry. Both faces are possible; no general endo ranking."
    )
    for label, smiles, arrows, product in [
        (
            "Cope rearrangement",
            "C=CCCC=C",
            [((0, 1), (1, 2), 0.45), ((2, 3), (3, 4), -0.45), ((4, 5), (5, 0), 0.45)],
            "C=CCCC=C",
        ),
        (
            "Claisen rearrangement",
            "C=COCC=C",
            [((0, 1), (0, 5), 0.5), ((4, 5), (3, 4), -0.5), ((2, 3), (1, 2), 0.5)],
            "O=CCCC=C",
        ),
        (
            "thermal 6pi closure",
            "C=CC=CC=C",
            [((0, 1), (1, 2), 0.45), ((2, 3), (3, 4), 0.45), ((4, 5), (5, 0), 0.6)],
            "C1C=CC=CC1",
        ),
        ("thermal 4pi closure", "C=CC=C", [((0, 1), (1, 2), 0.45), ((2, 3), (3, 0), 0.55)], "C1C=CC1"),
    ]:
        mechanism_library[label] = [
            mechanism_step(smiles, arrows, "Concerted electron flow · schematic connectivity"),
            mechanism_step(product, [], "Product · parent skeleton"),
        ]


_course_templates()
_RETRO_TEMPLATES.extend(_route_rules())
_RETRO_TEMPLATES.extend(_ADVANCED_CUTS)
for _element, _prefix in (("Cl", "chloro"), ("Br", "bromo")):
    _RETRO_TEMPLATES.append((
        f"Vicinal {_prefix}ether from an alkene",
        f"[CH3]O[CX4:5]-[CX4:6]{_element}>>[C:5]=[C:6]",
        f"alkene {_prefix}methoxylation",
        "Addition",
    ))


def _paired_rules():
    """Install matched transformations in the same registries as the course rules."""
    # A single template match is not evidence for a selective reduction.
    # Even two symmetry-equivalent sites can collapse into one mono-product.
    for name in ("LiAlH4 acid chloride reduction", "DIBAL-H acid chloride reduction",
                 "Rosenmund reduction"):
        reaction_restrictions.setdefault(name, {}).update({
            "multiple acyl halides": "C(=O)[Cl,Br].C(=O)[Cl,Br]",
        })
    reaction_restrictions["LiAlH4 acid chloride reduction"].update({
        "additional reducible carbonyl": "C(=O)Cl.C=O",
        "nitrile": "C#N", "epoxide": "[O;r3]", "nitro": "[N+](=O)[O-]",
    })
    # This acid reduction uses LiAlH4, not a chemoselective borane model.
    acid_competitors = {
        "aldehyde": "[CH](=O)[#6]", "ketone": "[#6]C(=O)[#6]", "ester": "C(=O)O[#6]",
        **_LAH_COMPETITORS,
    }
    reaction_restrictions["carboxylic acid reduction"] = {
        **acid_competitors,
        "multiple free acids": "C(=O)[OH].C(=O)[OH]",
    }
    name = "LiAlH4 diacid reduction"
    synthesis_library[name] = (
        "([CX3;$(C-[#6]):1](=[O:2])[OH].[CX3;$(C-[#6]):3](=[O:4])[OH])"
        ">>([CH2:1][OH:2].[CH2:3][OH:4])")
    reaction_conditions[name] = (
        "Excess LiAlH4, dry ether, then aqueous workup. Reduce both free acids together; "
        "formal carbonyl oxygen mapping neglects exchange.")
    reaction_restrictions[name] = {
        **acid_competitors,
        "additional acid": "C(=O)[OH].C(=O)[OH].C(=O)[OH]",
        "epoxide": "[O;r3]", "nitro": "[N+](=O)[O-]",
    }
    for label, tail, pattern in (
        ("propionylation", "CC", "[CH2][CH3]"),
        ("acryloylation", "C=C", "[CH]=[CH2]"),
        ("butyrylation", "CCC", "[CH2][CH2][CH3]"),
        ("isobutyrylation", "C(C)C", "[CH]([CH3])[CH3]"),
        ("benzoylation", "c1ccccc1", "c1[cH][cH][cH][cH][cH]1"),
    ):
        name = "Friedel-Crafts " + label
        synthesis_library[name] = "[cH:1]>>[c:1]C(=O)" + tail
        reaction_conditions[name] = f"ClC(=O){tail}, Lewis acid; workup"
        reaction_restrictions[name] = _FRIEDEL_CRAFTS_BLOCKS.copy()
        reaction_selectivity_notes[name] = reaction_selectivity_notes["Friedel-Crafts acetylation"]
        _RETRO_TEMPLATES.append((
            f"Aryl ketone from {name}", "[c:1]C(=O)" + pattern + ">>[cH:1]", name, "Aromatic"
        ))

    for name, rule, inverse, conditions, family in (
        ("Gattermann-Koch formylation", "[cH:1]>>[c:1]C=O",
         "[c:1][CH]=O>>[cH:1]", "CO/HCl, Lewis acid; simple arenes only", "Aromatic"),
        ("Gattermann-Koch formylation with CO",
         "[cH:1].[C-;D1:2]#[O+;D1:3]>>[c:1][CH+0:2]=[O+0:3]",
         "[c:1][CH+0:2]=[O+0:3]>>[cH:1].[CH0-:2]#[O+:3]",
         "Stock CO, HCl, AlCl3/CuCl; aqueous workup; simple arenes only", "Aromatic"),
        ("aromatic iodination", _HALOGENATION_SITE + "I",
         "[c:1]I>>[cH:1]", "Iodine with oxidant; electrophilic substitution", "Aromatic"),
        ("aryl halide cyanation", "[c:1][Br,I]>>[c:1]C#N",
         "[c:1]C#N>>[c:1]Br", "CuCN; aryl bromide or iodide", "Aromatic"),
        ("phenol Williamson synthesis", "[c:1][OH:2].[CX4;H2,H3:3][Br,I,Cl]>>[c:1][O:2][C:3]",
         "[c:1][O:2]!@[CX4;H2,H3:3]>>[c:1][OH:2].[C:3]Br", "Phenoxide, primary or methyl halide", "C-O disconnection"),
        ("phenol acetylation", "[c:1][OH:2]>>[c:1][O:2]C(=O)C",
         "[c:1][O:2]C(=O)[CH3]>>[c:1][OH:2]", "Acetic anhydride; check competing nucleophiles", "Protection"),
        ("aryl acetate hydrolysis", "[c:1][O:2]C(=O)[CH3]>>[c:1][OH:2]",
         "[c:1][OH:2]>>[c:1][O:2]C(=O)C", "Hydrolysis, neutral workup", "Protection"),
        ("six-membered ketal protection", "[#6:1][C:2](=O)[#6:3]>>[#6:1][C:2]1([#6:3])OCCCO1",
         "[#6:1][C:2]1([#6:3])O[CH2][CH2][CH2]O1>>[#6:1][C:2](=O)[#6:3]",
         "1,3-Propanediol, catalytic acid; equilibrium", "Protection"),
        ("1,4-diol acetonide formation",
         "[OH:1][CH2:2][CX4:3][CX4:4][CH2:5][OH:6].[CH3:7][C:8](=O)[CH3:9]"
         ">>[O:1]1[C:2][C:3][C:4][C:5][O:6][C:8]1([C:7])[C:9]",
         "[O:1]1[CH2:2][CX4:3][CX4:4][CH2:5][O:6][C:8]1([CH3:7])[CH3:9]"
         ">>[OH:1][C:2][C:3][C:4][C:5][OH:6].[C:7][C:8](=O)[C:9]",
         "Acetone, catalytic acid, water removal; formal seven-membered ketal, check competing carbonyls",
         "Protection"),
        ("Weinreb amide formation", "[#6:1][C:2](=[O:3])Cl>>[#6:1][C:2](=[O:3])N(C)OC",
         "[#6:1][C:2](=[O:3])N([CH3])O[CH3]>>[#6:1][C:2](=[O:3])Cl",
         "N,O-Dimethylhydroxylamine and base", "Acyl substitution"),
        ("Weinreb Grignard addition", "[#6:1][C:2](=[O:3])N([CH3])O[CH3].[#6:4][Mg][Br,Cl,I]>>[#6:1][C:2](=[O:3])[#6:4]",
         "[#6:1][C:2](=[O:3])!@[#6:4]>>[#6:1][C:2](=[O:3])N(C)OC.[#6:4][Mg]Br",
         "Grignard reagent then workup; chelated intermediate limits overaddition", "C-C disconnection"),
        ("Weinreb amide reduction", "[#6:1][C:2](=[O:3])N([CH3])O[CH3]>>[#6:1][CH:2]=[O:3]",
         "[#6:1][CH:2]=[O:3]>>[#6:1][C:2](=[O:3])N(C)OC",
         "Controlled hydride reduction of a Weinreb amide, then workup", "Reduction"),
        ("gamma lactonization", "[OH:1][CX4:2][CX4:3][CX4:4][C:5](=[O:6])[OH]>>[O:1]1[C:2][C:3][C:4][C:5]1=[O:6]",
         "[O:1]1[CX4:2][CX4:3][CX4:4][C:5]1=[O:6]>>[OH:1][C:2][C:3][C:4][C:5](=[O:6])O",
         "Acid-catalysed five-membered ester formation", "Acyl substitution"),
        ("terminal alkyne deuteration", "[CH;D1:1]#[C:2]>>[C:1]([2H])#[C:2]",
         "[2H][C:1]#[C:2]>>[CH:1]#[C:2]", "Acetylide formation then D2O", "FGI"),
        ("alkyl bromide iodide exchange", "[CX4;H2,H3:1]Br>>[C:1]I",
         "[CX4;H2,H3:1]I>>[C:1]Br", "NaI in acetone; methyl and primary bromides", "FGI"),
        ("PBr3 alcohol substitution", "[C@;X4;!H0;+0:1][OH]>>[C@@:1]Br",
         "[C@;X4;!H0;+0:1]Br>>[C@@:1]O", "PBr3; backside displacement with inversion", "FGI"),
        ("primary alcohol to azide", "[CX4;H2,H3:1][OH]>>[C:1]N=[N+]=[N-]",
         "[CX4;H2,H3:1]N=[N+]=[N-]>>[C:1]O", "DPPA/DBU; primary alcohol substitution", "FGI"),
        ("oxime dehydration", "[#6:1][CH:2]=[N:3][OH]>>[#6:1][CH0:2]#[N:3]",
         "[#6:1][C:2]#[N:3]>>[#6:1][CH:2]=[N:3]O", "Aldoxime dehydration; acetic anhydride", "Elimination"),
        ("benzyl alcohol oxidation", "[c:1][CH2;!h0:2][OH;D1;+0:3]>>[c:1][C:2]=[OH0:3]",
         "[c:1][CH:2]=[O:3]>>[c:1][C:2][OH:3]", "Activated MnO2; benzylic alcohol", "Oxidation"),
        ("allylic alcohol oxidation",
         "[C:1]=[C:2][CX4;H1,H2;!h0;!$(C(O)[!#6;!#1]):3][OH;D1;+0:4]>>[C:1]=[C:2][C:3]=[OH0:4]",
         "[C:1]=[C:2][CX3;!$(C(=O)[!#6;!#1]):3]=[O:4]>>[C:1]=[C:2][C:3][OH:4]",
         "Activated MnO2; allylic alcohol", "Oxidation"),
    ):
        library = coupling_library if "." in rule.split(">>")[0] else synthesis_library
        library[name] = rule
        reaction_conditions[name] = conditions
        _RETRO_TEMPLATES.append((f"Trace back through {name}", inverse, name, family))
    for name in ("Gattermann-Koch formylation", "Gattermann-Koch formylation with CO"):
        reaction_restrictions[name] = {
            **_FRIEDEL_CRAFTS_BLOCKS, "phenol or aryl ether": "cO",
            "heteroarene": "[n,o,s]",
            "CO mixed with additional atoms": "[C-]#[O+].[*]",
        }
    reaction_restrictions["terminal alkyne deuteration"] = _PROTIC_GROUPS
    reaction_stereochemistry["PBr3 alcohol substitution"] = "Backside displacement inverts the reacting center."
    reaction_restrictions["Weinreb Grignard addition"] = reaction_restrictions["organolithium formation"]
    for name in ("Grignard addition", "Grignard epoxide opening", "organolithium addition",
                 "Grignard nitrile addition", "organolithium nitrile addition", "Weinreb Grignard addition"):
        reaction_restrictions[name] = {
            **reaction_restrictions[name], "nitro group": "[N+](=O)[O-]",
        }
    reaction_restrictions["Wittig ylide formation"] = {
        **_PROTIC_GROUPS, "unprotected aldehyde": "[CH](=O)[#6]",
    }
    for name in ("Grignard formation", "organolithium formation", "Kumada coupling"):
        reaction_restrictions[name] = {
            **reaction_restrictions["organolithium formation"],
            "nitro group": "[N+](=O)[O-]", "acyl halide": "C(=O)[Cl,Br]",
            "amide": "C(=O)N", "terminal alkyne": "[CH]#C",
        }


_paired_rules()


def _family_rules():
    from ._advanced_families import _CN_ALKYL, _CN_SULFONATE, _HANTZSCH, _advanced_restrictions
    from ._ring_extensions import _AMINOTHIAZOLE
    reaction_stereochemistry[_CN_ALKYL] = reaction_stereochemistry["halide to nitrile"]
    reaction_stereochemistry[_CN_SULFONATE] = reaction_stereochemistry["sulfonate to nitrile"]
    reaction_restrictions.update(_advanced_restrictions())
    reaction_restrictions.setdefault("alcohol acylation with acid chloride", {}).update({
        "competing carboxylate acylation": "C(=O)[OH,O-]",
    })
    # A free dialkylamine can consume an acyl or sulfonyl halide before
    # aryl coupling. Install that electrophile afterwards.
    reaction_restrictions.setdefault("aryl halide amination", {}).update({
        "competing acyl or sulfonyl halide": "[$(C(=O)[Cl,Br]),$(S(=O)(=O)[Cl,Br])]",
    })
    for name in ("Williamson ether synthesis", "phenol Williamson synthesis"):
        reaction_restrictions.setdefault(name, {})["competing anhydride acylation"] = "C(=O)OC(=O)"
    # A competing acyl substitution or aqueous workup consumes an acid
    # halide before the nominal endpoint can be isolated.
    for name in ("Williamson ether synthesis", "phenol Williamson synthesis",
                 "Clemmensen reduction", "Wolff-Kishner reduction",
                 "dimethyl acetal hydrolysis", "diethyl acetal hydrolysis"):
        reaction_restrictions.setdefault(name, {})["competing acyl halide"] = "C(=O)[Cl,Br]"
    for name in ("benzylic bromination", "radical bromination", "radical chlorination"):
        reaction_restrictions.setdefault(name, {}).update({
            "free amine susceptible to halogenation": "[NX3;H1,H2;!$(N[C,S,P]=[O,S])]",
            "free thiol": "[SH]",
        })
    for name, rule, inverse, conditions, inputs, _ in _families():
        library = coupling_library if len(inputs) == 2 else synthesis_library
        library[name] = rule
        reaction_conditions[name] = conditions
        mask = name.endswith(("protection", "deprotection"))
        if mask:
            protection_library[name] = rule
        if inverse:
            category = "Protection" if mask else "Coupling" if len(inputs) == 2 else "FGI"
            _RETRO_TEMPLATES.append((f"Trace back through {name}", inverse, name, category))
            if name in (*_HANTZSCH, _AMINOTHIAZOLE):
                # The ring does not identify the lost halide. A chloride
                # may have to be prepared several steps before cyclization.
                chloride = inverse.replace("[C:1](Br)", "[C:1](Cl)")
                _RETRO_TEMPLATES.append((f"Trace back through {name}", chloride, name, category))
    reaction_restrictions["Weinreb organolithium addition"] = reaction_restrictions["Weinreb Grignard addition"]
    reaction_restrictions["aryl boronic acid preparation"] = reaction_restrictions["Grignard formation"]
    reaction_restrictions["arene succinylation"] = {
        **_FRIEDEL_CRAFTS_BLOCKS, **_PROTIC_GROUPS, "heteroarene": "[n,o,s]",
        "Lewis-basic amine": "[NX3;!$(NC=O)]",
    }
    for name in ("Reformatsky addition", "HWE enone formation", "Grignard copper-catalyzed vinyl addition",
                 "Dieckmann 5-membered closure", "Dieckmann 6-membered closure"):
        reaction_restrictions[name] = {**_PROTIC_GROUPS, "acyl halide": "C(=O)[Cl,Br]"}
    for size in (5, 6):
        reaction_restrictions[f"Dieckmann {size}-membered closure"].update({
            "competing aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
            "additional ester": "C(=O)O[#6].C(=O)O[#6].C(=O)O[#6]",
        })
        reaction_restrictions[f"diethyl Dieckmann {size}-membered closure"] = (
            reaction_restrictions[f"Dieckmann {size}-membered closure"].copy())
        reaction_restrictions[f"keto ester Claisen {size}-membered closure"] = {
            **_PROTIC_GROUPS, "additional carbonyl": "C=O.C=O.C=O",
        }
    for name in ("cyclic ketone alpha acylation", "cyclic ketone alpha formylation",
                 "cyclic silyl enol ether formation", "Saegusa-Ito oxidation"):
        reaction_restrictions[name] = {
            **_PROTIC_GROUPS, "multiple carbonyls on one partner": "C=O.C=O",
            "acyl halide": "C(=O)[Cl,Br]",
        }
    reaction_restrictions["fused intramolecular Michael addition"] = {
        **_PROTIC_GROUPS, "additional carbonyl": "C=O.C=O.C=O",
    }
    reaction_selectivity_notes["enolate alkylation"] = (
        "For simple saturated 1,3-diketones and beta-keto esters, compare C-alkylation sites "
        "after single deprotonation. Dianions, O-alkylation and product ratios are not modeled."
    )
    for name in ("HWE enone formation", "Grignard copper-catalyzed vinyl addition"):
        reaction_restrictions[name]["multiple carbonyls on one partner"] = "C=O.C=O"
    reaction_restrictions["terminal alkene to keto aldehyde"] = {
        "competing alkene": "C=C.C=C", "vicinal diol": "[OH][CX4][CX4][OH]",
    }
    for name in ("cyclic beta-keto ester hydrolysis and decarboxylation",
                 "cyclic ethyl beta-keto ester hydrolysis and decarboxylation",
                 "acetoacetic ester hydrolysis and decarboxylation"):
        reaction_restrictions[name] = {"multiple esters": "C(=O)O[#6].C(=O)O[#6]"}
    for name in ("nitroalkane Michael addition", "malonate Michael addition to nitroalkene",
                 "malonate Michael addition to unsaturated nitrile"):
        reaction_restrictions[name] = {
            "free acid": "C(=O)[OH]", "acyl halide": "C(=O)[Cl,Br]",
            "competing thiol": "[SH]", "competing free amine": "[NX3;!H0;!$(NC=O)]",
        }
    for name in ("dithiane alkylation", "nitrile alpha alkylation"):
        reaction_restrictions[name] = _PROTIC_GROUPS


_family_rules()

# A six-carbon diacid can come from opening a cyclohexene. Only propose
# this finite inverse when both acid ends belong to the same carbon chain.
_RETRO_TEMPLATES.append((
    "Six-carbon diacid from oxidative ring opening",
    "[OH][C:1](=O)[CX4:2][CX4:3][CX4:4][CX4:5][C:6](=O)[OH]"
    ">>[CH:1]1[C:2][C:3][C:4][C:5][CH:6]=1",
    "oxidative alkene cleavage", "FGI",
))


def _compatibility_rules():
    # Apply to both reaction partners. The disconnected SMARTS is evaluated
    # on one input at a time: a separate carbonyl electrophile is expected.
    quench = {
        "terminal alkyne": "[CH]#[C;!$([C][Mg,Li])]",
        "amide or sulfonamide N-H": "[NX3;!H0][C,S](=O)",
        "aromatic N-H": "[nH]",
        "enol or other acidic O-H": "[OH;!$([OH][CX4]);!$([OH]c);!$([OH]C=O)]",
        "nitro group": "[N+](=O)[O-]",
    }
    for name, rule in {**synthesis_library, **coupling_library}.items():
        reactants = rule.split(">>")[0]
        if "[Mg" in reactants or "[Li" in reactants:
            reaction_restrictions[name] = {
                **reaction_restrictions.get(name, {}),
                **quench,
                "electrophile on organometallic donor": "[#6][Mg,Li].[$(C=O),$(C#N),$(C1CO1)]",
            }
    for name in ("Grignard formation", "organolithium formation"):
        reaction_restrictions[name].update(quench)
    # These unary shortcuts omit RMgX from the reactant SMARTS. They
    # still need the same acid/base screen as the explicit two-input step.
    for name in ("aldehyde methyl addition", "ketone methyl addition",
                 "ketone ethyl addition", "ketone phenyl addition"):
        reaction_restrictions[name] = {**reaction_restrictions.get(name, {}),
                                       **reaction_restrictions["Grignard addition"]}
    for name in ("Grignard nitrile addition", "organolithium nitrile addition"):
        reaction_restrictions[name]["competing carbonyl"] = "[CX3]=O"
    reaction_restrictions["acetylide alkylation"] = {
        "free O-H or S-H": "[OH,SH]",
        "free N-H": "[#7;!H0]",
        "competing carbonyl": "[CX3]=O",
    }
    for name, donor in (("acetylide methylation", "methyl"), ("acetylide ethylation", "ethyl")):
        reaction_restrictions[name] = reaction_restrictions["acetylide alkylation"].copy()
        reaction_conditions[name] = (
            f"Deprotonate a neutral terminal alkyne first, or start with the acetylide. "
            f"Then use a {donor} halide. The added carbon comes from reagent."
        )

    # A single-site answer must not imply the second group survives excess LAH.
    for name in ("LiAlH4 ketone reduction", "LiAlH4 aldehyde reduction"):
        reaction_restrictions[name] = {
            "competing acyl derivative or acid": "[CX3](=O)[O,N,Cl,Br]",
            "competing nitrile": "C#N",
        }
    reaction_restrictions["LiAlH4 ketone reduction"]["competing aldehyde"] = "[CH](=O)[#6]"
    reaction_restrictions["LiAlH4 aldehyde reduction"]["competing ketone"] = "[#6]C(=O)[#6]"
    reaction_restrictions.setdefault("benzyl deprotection", {})["reducible imine"] = "C=N"
    # Aromatic lactams such as N-substituted pyridones have an aromatic
    # carbonyl carbon in RDKit; ordinary C(=O)N checks miss these sites.
    for name in ("LiAlH4 amide reduction", "LiAlH4 ester reduction",
                 "LiAlH4 nitrile reduction", "LiAlH4 acid chloride reduction",
                 "LiAlH4 aldehyde reduction", "LiAlH4 ketone reduction",
                 "carboxylic acid reduction", "LiAlH4 diacid reduction", "epoxide reduction"):
        reaction_restrictions.setdefault(name, {})["competing aromatic lactam"] = "O=c:n"
    # The generic Br2/FeBr3 and Cl2/FeCl3 profiles are unsuitable defaults
    # for acid-sensitive furans. Keep explicit mild donor routes separate.
    reaction_restrictions["aromatic chlorination"]["Lewis acid sensitive furan"] = "o1cccc1"
    # The named site comparison can still enumerate mild ring bromination.
    # Require an explicit donor for alkylfurans with side-chain C-H sites.
    reaction_restrictions["aromatic bromination"]["alkylfuran: check side-chain bromination"] = (
        "[CX4;!H0]-[c;$(c1occc1),$(c1cocc1)]")


_compatibility_rules()


def _pi_faces(reactant, ends, inner=None):
    """Read relative sides of two projecting ligands. Unspecified geometry remains unknown."""
    a, b = ends
    bond = reactant.GetBondBetweenAtoms(a, b)
    refs = list(bond.GetStereoAtoms())
    if bond.GetBeginAtomIdx() != a:
        refs.reverse()
    if len(refs) == 2 and bond.GetStereo() in (
        Chem.BondStereo.STEREOE,
        Chem.BondStereo.STEREOZ,
        Chem.BondStereo.STEREOCIS,
        Chem.BondStereo.STEREOTRANS,
    ):
        sign = 1 if bond.GetStereo() in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS) else -1
        if inner is not None and refs[1] != inner:
            sign = -sign
        return refs, sign
    rings = [r for r in reactant.GetRingInfo().AtomRings() if a in r and b in r and len(r) <= 7]
    if len(rings) == 1:
        ring = rings[0]
        refs = [
            next(
                n.GetIdx()
                for n in reactant.GetAtomWithIdx(i).GetNeighbors()
                if n.GetIdx() in ring and n.GetIdx() != j
            )
            for i, j in ((a, b), (b, a))
        ]
        return refs, 1 if inner is None or refs[1] == inner else -1
    return None


def _cycle_variants(name, mols, product):
    """Transfer alkene geometry in a common ring traversal frame using neighbor permutations."""
    Chem.SanitizeMol(product)
    da = name == "Diels-Alder"
    size = 6 if da or "6pi" in name else 4
    mapped = {
        a.GetIntProp("old_mapno"): a.GetIdx() for a in product.GetAtoms() if a.HasProp("old_mapno")
    }

    def source(i):
        return product.GetAtomWithIdx(mapped[i]).GetIntProp("react_atom_idx")

    plans = []
    end = 4 if da else size
    if not da and size == 6:
        # The two continuing arms, not necessarily the CIP-priority
        # substituents, must lie on the same side of the central alkene.
        central = _pi_faces(mols[0], (source(3), source(4)), source(5))
        if central:
            refs, sign = central
            if (sign if refs[0] == source(2) else -sign) < 0:
                return
    first = _pi_faces(mols[0], (source(1), source(2)), source(3))
    last = _pi_faces(mols[0], (source(end), source(end - 1)), source(end - 2))
    if first and last:
        factor = -1 if name in ("thermal 4pi closure", "photochemical 6pi closure") else 1
        plans.append((0, 1, end, first[0][0], last[0][0], first[1] * last[1] * factor))
    if da:
        pair = _pi_faces(mols[1], (source(5), source(6)))
        if pair:
            plans.append((1, 5, 6, *pair[0], pair[1]))
    # A monosubstituted terminal alkene has no E/Z descriptor, yet either
    # face can give a new stereocenter relative to a rigid diene bridge.
    if da and not pair and plans:
        for k, other in ((5, 6), (6, 5)):
            lig = [
                n.GetIdx()
                for n in mols[1].GetAtomWithIdx(source(k)).GetNeighbors()
                if n.GetIdx() != source(other)
            ]
            if len(lig) == 1 and mols[1].GetAtomWithIdx(source(other)).GetTotalNumHs() == 2:
                plans.append((1, k, k, lig[0], lig[0], 1))
    from itertools import product as face_choices

    choices = [(1, -1)] * len(plans)
    single = _da_single_end(first, last) if da else None
    if single and not pair:
        # A terminal dienophile has no E/Z label. Its substituted carbon
        # can still become stereogenic relative to a single defined diene end.
        free = source(4 if first else 1)
        if (mols[0].GetAtomWithIdx(free).GetTotalNumHs() != 2
                or not any(mols[1].GetAtomWithIdx(source(i)).GetTotalNumHs() == 2 for i in (5, 6))):
            single = None
        else:
            for k, other in ((5, 6), (6, 5)):
                atom = mols[1].GetAtomWithIdx(source(k))
                if mols[1].GetAtomWithIdx(source(other)).GetTotalNumHs() != 2:
                    continue
                refs = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != source(other)]
                if refs:
                    plans.append((1, k, k, refs[0], refs[0], 1))
                    choices.append((1, -1))
                    break
            # Keep the original unassigned graph for structural route matching.
            witness = Chem.Mol(product)
            witness.SetBoolProp("_daWitness", True)
            yield (witness,)
    if single:
        plans.append(single)
        choices.append((None, 1, -1) if pair else (1, -1))
    for faces in face_choices(*choices):
        variant = Chem.Mol(product)
        for face, (which, left, right, r1, r2, relative) in zip(faces, plans):
            if face is None:
                continue
            for i, ref, orient in ((left, r1, face), (right, r2, face * relative)):
                center = variant.GetAtomWithIdx(mapped[i])
                nbrs = [a.GetIdx() for a in center.GetNeighbors()]
                prev, nxt = mapped[(i - 2) % size + 1], mapped[i % size + 1]
                external = [a for a in center.GetNeighbors() if a.GetIdx() not in (prev, nxt)]
                ligand = next(
                    (
                        a.GetIdx()
                        for a in external
                        if a.HasProp("react_idx")
                        and a.GetIntProp("react_idx") == which
                        and a.GetIntProp("react_atom_idx") == ref
                    ),
                    None,
                )
                if ligand is None:
                    continue
                if len(nbrs) == 3:
                    nbrs.append(None)
                reference = [prev, nxt, ligand, next(k for k in nbrs if k not in (prev, nxt, ligand))]
                p = [reference.index(k) for k in nbrs]
                parity = sum(v > u for j, v in enumerate(p) for u in p[j + 1 :])
                center.SetChiralTag(
                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                    if orient * (-1) ** parity > 0
                    else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                )
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        if single and None in faces:
            variant.SetBoolProp("_daWitness", True)
        yield (variant,)
