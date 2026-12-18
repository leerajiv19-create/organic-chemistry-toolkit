"""Manually encoded OpenStax McMurry 10e additional problems; no answer fields."""

targets = dict(acid=20, substitution=40, unsaturated=35, stereo=35,
               aromatic=25, carbonyl=40, enolate=25, organometallic=25,
               multistep=30, retro=25, spectra=30, advanced=20)
rows = {}


def add(area, number, op, *args):
    assert number not in rows and area in targets
    rows[number] = [area, op, *args]


def batch(area, number, op, structures, *rest):
    for letter, structure in zip("abcdefghijklmnopqrstuvwxyz", structures.split()):
        add(area, number + letter, op, structure, *rest)


def reactions(area, number, substrate, reagents):
    for letter, reagent in zip("abcdefghijklmnopqrstuvwxyz", reagents.split(";")):
        if reagent != "-":
            add(area, number + letter, "product", substrate, *reagent.split(":"))


add("acid", "2-44", "acid", "CC(C)=O", "CC(=O)CC(C)=O", "Oc1ccccc1", "CC(=O)O")
add("acid", "2-46", "base", "N", "CN")
add("acid", "2-47", "acid", "O", "CC(C)(C)O")
add("acid", "2-64a", "acid", "Oc1ccccc1", "O=C(O)c1ccccc1")
add("acid", "2-64b", "acid", "CCCO", "N")
add("acid", "2-64c", "acid", "C[N+](=O)[O-]", "C")
add("acid", "20-36a", "acid", "CC(=O)O", "O=C(O)C(=O)O", "O=CO")
add("acid", "20-36b", "acid", "O=C(O)c1ccc(Br)cc1", "O=C(O)c1ccc([N+](=O)[O-])cc1",
    "O=C(O)c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]")
add("acid", "20-36c", "acid", "FCC(=O)O", "FCCC(=O)O", "ICC(=O)O")
add("acid", "20-37a", "acid", "CC(=O)O", "O", "C")
add("acid", "20-37b", "acid", "O=C(O)c1ccccc1", "O=C(O)c1ccc([N+](=O)[O-])cc1", "C#C")
add("acid", "20-37c", "acid", "O", "CCO", "O=CO")
add("acid", "20-40", "percent", 3.42, 3.0)
add("acid", "20-41", "percent", 5.61, 6.0)
add("acid", "22-38", "acid", "CCC(=O)O", "CCO", "CCNCC", "COC", "CC(=O)CC(C)=O", "ClC(Cl)(Cl)C(=O)O")
add("acid", "24-69", "base", "o1cncc1", "c1cc[nH]c1")
for part, s in zip("abcd", ["O","CS(C)=O","CCCC","CC(C)=O"]):
    add("acid", "9-56"+part, "acid", "CCC#C", s)

batch("stereo", "5-32", "centers", "CC(C)CC(C)CCC CCC(C)(C)CC(CC)CC Cl[C@H]1C[C@@H](Cl)CCC1")
add("stereo", "5-36", "centers", "CCC1OC(=O)C(C)C(O)C(C)C(O)C(C)(O)CC(C)C(=O)C(C)C(O)C1C")
batch("stereo", "5-43", "cip", "C[C@H](O)CC c1ccccc1[C@@H](Cl)C OC[C@H](OC)C(=O)O")
batch("stereo", "5-44", "cip", "O[C@@H]1[C@@H](Cl)CCCC1 CC[C@@H]1C[C@@H](C)CCC1 O[C@@]1(C)C[C@](O)(C)CC1")
batch("stereo", "5-47", "cip", "C[C@H](Br)[C@H](Br)C c1ccccc1C[C@H](O)[C@H](N)C(=O)O")
batch("stereo", "5-52", "meso", "CC(O)CCC(O)C CC1CC(C)CCC1 CC1C(C)CC(O)C1")
add("stereo", "5-54a", "centers", "O=CC(O)C(O)C(O)CO")
add("stereo", "5-54b", "isomers", "O=CC(O)C(O)C(O)CO")
batch("stereo", "5-62", "isomers", "O=C(O)C1C(C(=O)O)CC1 O=C(O)C1CC(C(=O)O)C1")
add("stereo", "5-65b", "meso", "CCC(O)CC(O)CC")
add("stereo", "5-71", "isomers", "CC(Br)C(Cl)C(Br)C")
add("stereo", "5-72a", "isomers", "CC1CCC(C)CC1")
add("stereo", "5-73a", "isomers", "CC1CC(C)CCC1")
add("stereo", "5-55", "self", "OC[C@H](O)[C@H](O)[C@H](O)CO")
add("stereo", "5-64", "self", "N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O")
batch("stereo", "5-70b.", "centers", "ClCC(C)CCCl ClCC(Cl)(C)CC")
add("stereo", "5-50", "cip", "O=C[C@H](O)[C@@H](O)[C@H](O)CO")
add("stereo", "5-67", "cip", "O=[N+]([O-])c1ccc([C@@H](O)[C@H](NC(=O)C(Cl)Cl)CO)cc1")
# Substitute I, Br, Cl and F for abstract ranks 1 to 4, respectively.
batch("stereo", "5-30", "cip", "I[C@](F)(Br)Cl Cl[C@](Br)(I)F F[C@](I)(Cl)Br")
batch("stereo", "5-41", "cip", "F[C@](I)(Br)Cl Cl[C@](F)(Br)I F[C@](Cl)(I)Br")

reactions("unsaturated", "8-40", "C=Cc1ccccc1",
          "alkene hydrogenation;bromination;dihydroxylation;alkene chlorohydrin formation;alkene cyclopropanation;epoxidation")
for letter, op in zip("abcd", ["reductive ozonolysis", "oxidative alkene cleavage", "internal alkene hydroboration", "alkene hydration"]):
    add("unsaturated", "8-42"+letter, "product", "C1=CCCCC1" if letter=="b" else "CC1=CCCCC1", op)
add("unsaturated", "8-26a", "product", "CC1=C(C)CCCC1", "bromination")
add("unsaturated", "8-26b", "product", "C=Cc1ccccc1", "alkene chlorination")
add("unsaturated", "8-26c", "product", "C/C=C\\C", "alkene chlorination")
batch("unsaturated", "8-28", "product", "CC1=CCCCC1 C/C=C\\C", "epoxidation")
add("unsaturated", "9-52", "product", "CCCCCC=O", "acetylide carbonyl addition", "C#[C-]")
reactions("unsaturated", "9-30", "C#C/C=C/c1ccccc1", "H2/Pd;Lindlar reduction")
reactions("unsaturated", "9-31", "C#CCCCC", "terminal alkyne hydrobromination;Cl2;Lindlar reduction;acetylide methylation;terminal alkyne hydration;2 HCl")
reactions("unsaturated", "9-32", "CCCCC#CCCCC", "Lindlar reduction;dissolving metal reduction;alkyne dibromination;BH3;internal alkyne hydration;alkyne complete hydrogenation")
reactions("unsaturated", "9-33", "CC#CCCC", "alkyne tetrabromination;internal alkyne hydrobromination;excess HBr;dissolving metal reduction;internal alkyne hydration")

tos = "OS(=O)(=O)c1ccc(C)cc1"
for case, data in {
    "25a": ("CCC"+tos, "sulfonate to bromide"), "25b": ("CC(C)CCBr", "acetylide alkylation", "CC#[C-]"),
    "25c": ("ICC1CCCCC1", "KCN"), "25d": ("Cl[C@H]1COCC1", "NaSMe"),
    "27a": ("CCC(C)(C)O", "H2SO4"), "27b": ("C=CC(Cl)C", "NaOAc"),
    "27c": ("CC1CCC(C)C(O)C1", "H2SO4"),
    "28a": ("C[C@H]1CCCC[C@H]1Cl", "NaOMe"), "28b": ("CC(C)CBr", "KOtBu"),
    "28c": ("CC(C)(C)C(C)"+tos, "NaOMe"),
    "29a": ("CCC(O)CC(C)=O", "aldol dehydration"), "29b": ("O=C1C(C)C(O)CCC1", "aldol dehydration"),
    "29c": ("O=CC(C)C(O)C", "aldol dehydration"), "30a": ("CC(=O)C1C(O)CCCC1", "aldol dehydration"),
    "30b": ("CCI", "Williamson ether synthesis", "Oc1ccccc1"), "30c": ("CC[C@](I)(C)CCC", "MeOH"),
    "30d": ("CCC1(Br)CC1", "NaOEt"), "52": ("CC(C)C(C)(Br)CC", "HOAc"),
    "54a": ("CC(Br)CC", "KOtBu"), "54b": ("FC1CCCCC1", "NaOH"), "54c": ("CC1(O)CCCCC1", "SOCl2"),
    "58a": ("C[C@H]1CC[C@@H]("+tos+")CC1", "KCN"), "58b": ("CC[C@H](C)C(C)(C)Br", "NaOMe"),
    "58c": ("C[C@]1(Cl)[C@H](C)CCC1", "MeOH"), "59": ("C[C@H]("+tos+")COC", "NaCN"),
    "62": ("CC1CCC(C)(Br)CC1", "H2O"), "64a": ("CC/C=C/Cl", "NaNH2"),
    "64b": ("c1ccccc1/C(Br)=C/C", "NaNH2"), "64c": ("Cl/C=C\\C", "NaNH2"),
}.items():
    add("substitution", "11-"+case, "product", *data)
reactions("substitution", "11-50", "CCCBr", "NaNH2;KOtBu;NaI;NaCN;NaCCH;Mg then H2O")
reactions("substitution", "17-46", "CCCCCO", "PBr3;SOCl2")
reactions("substitution", "17-50", "CC1(O)CCCCC1", "-;HBr;H2SO4")
add("substitution", "8-29a", "product", "C1CC2OC2C1", "epoxide hydrolysis")

batch("spectra", "13-34", "H", "CC1(C)CCCCC1 CCCOC c1ccc2ccccc2c1 C=Cc1ccccc1 C=CC(=O)OCC")
batch("spectra", "13-36", "HC", "CC(C)=C(C)C CC1(C)CCC(=O)CC1 CC(C)=O CC(C)(C)C(=O)OC Cc1ccc(C)cc1 CC1(C)CC1")
add("spectra", "13-25", "HC", "CC1=CC(=O)CCC1")
batch("spectra", "13-46", "C", "C[C@H]1C[C@@H](C)CCC1 C[C@H]1C[C@H](C)CCC1")
signals = "CC1(C)CCCCC1 CCOC CC(C)(C)C1CCCCC1 C#CC(C)CC C[C@H]1[C@@H](C)CCCC1 O=C1CCCCC1"
batch("spectra", "13-47", "C", signals)
batch("spectra", "13-48", "dept", signals)
batch("spectra", "13-38", "splitting", "CC(C)C CCC(=O)OC C/C=C/C")
add("spectra", "13-39", "splitting", "CCC(=O)OC(C)C")

batch("aromatic", "16-46", "direction", "CN(C)c1ccccc1 C1CCCC1c1ccccc1 CCOc1ccccc1 O=C(C1CCCCC1)c1ccccc1")
batch("aromatic", "16-47", "direction", "Brc1ccccc1 N#Cc1ccccc1 O=C(O)c1ccccc1 O=[N+]([O-])c1ccccc1 O=S(=O)(O)c1ccccc1 COc1ccccc1")
batch("aromatic", "16-49", "product", "Brc1ccccc1 Oc1cccc(Br)c1 Nc1ccc(Cl)cc1 O=[N+]([O-])c1ccc(Cl)cc1Cl Oc1ccc(Cl)cc1Cl O=C(O)c1ccccc1 Cc1ccc(S(=O)(=O)O)cc1 Cc1cc(Br)ccc1Br", "Friedel-Crafts methylation")
batch("aromatic", "16-50", "product", "Oc1cccc([N+](=O)[O-])c1 Cc1ccccc1C O=C(O)c1ccc([N+](=O)[O-])cc1 Brc1ccc(S(=O)(=O)O)cc1", "aromatic chlorination")
batch("aromatic", "16-51", "product", "Fc1ccccc1 Oc1cccc(Br)c1 Clc1cccc(Cl)c1", "aromatic sulfonation")

for i, s in enumerate(["O=CCc1ccccc1", "CC(=O)c1ccccc1"], 1):
    reactions("carbonyl", f"19-57.{i}", s, "NaBH4;DMP;oxime formation;-;MeOH/H+;Wolff-Kishner reduction;Wittig methylenation;cyanohydrin formation")
    add("organometallic", f"19-57.{i}d", "product", s, "Grignard addition", "C[Mg]Br")
for case, s in zip(["48","49","50"], ["CCC(=O)Cl","CCC(=O)OC","CCC(=O)N"]):
    reactions("carbonyl", "21-"+case, s, "-;LiAlH4;-;H3O+;cyclohexanol;aniline;NaOAc")
    add("organometallic", "21-"+case+"a", "product", s, "Gilman", "c1ccccc1[Cu-]c1ccccc1")
    add("organometallic", "21-"+case+"c", "product", s, "CH3MgBr", "C[Mg]Br")
add("organometallic", "21-51", "product", "COC(=O)OC", "PhMgBr", "c1ccccc1[Mg]Br")
add("organometallic", "21-53a", "product", "CCOC(=O)C1CCCCC1", "ester Grignard acyl substitution", "CC[Mg]Br")
for letter, s, op in zip("bcdef", "CC(C)CCC(=O)OC ClC(=O)C1CCCC1 O=C(O)[C@H]1[C@@H](C)CCCC1 C=CC(C)CC(=O)OC OC1CCCCC1".split(),
                         ["DIBAL-H ester reduction", "MeNH2", "methyl ester formation", "LiAlH4", "acetyl alcohol protection"]):
    add("carbonyl", "21-53"+letter, "product", s, op)
carvone = "C=C(C)C1CC=C(C)C(=O)C1"
reactions("carbonyl", "19-63", carvone, "-;LiAlH4;MeNH2;-;H2/Pd;cyclic ketal protection;Wittig ethylidenation")
add("organometallic", "19-63a", "product", carvone, "Gilman", "C[Cu-]C")
add("organometallic", "19-63d", "product", carvone, "Grignard addition", "c1ccccc1[Mg]Br")
add("carbonyl", "17-46c", "product", "CCCCCO", "DMP")

batch("organometallic", "17-42", "grignard", "CC(O)CC CCC(O)CC C=C(C)CO OC(c1ccccc1)(c1ccccc1)c1ccccc1 CC(C)(O)c1ccccc1 OCC1=CCCCC1")
batch("organometallic", "17-44", "grignard", "CC(C)(C)O CCC1(O)CCCCC1 CCC(O)(CC)c1ccccc1 CC(O)(CCC)c1ccccc1 Cc1ccc(CCO)cc1 CC(C)(O)CC1CCCC1")
add("organometallic", "19-59c", "grignard", "OC1(c2ccccc2)CCCCC1")
batch("retro", "17-43", "reduction", "CCCCC(C)(C)CO CC(O)C(C)(C)C CCC(O)C1CCCCC1")
batch("retro", "8-41", "alkene", "CC(C)CCCC CC1CCCCC1C CC(Br)C(Br)CC(C)C CC(Cl)C(C)CCC CCCC(O)C C1CCC2(CC1)CC2")
batch("retro", "23-49", "aldol", "O=C(/C=C/c1ccccc1)c1ccccc1 CC(C)C(=O)C1=CCCCC1 O=CC1=CCc2ccccc21 O=C1C(c2ccccc2)=C(c2ccccc2)C(c2ccccc2)=C1c1ccccc1")
batch("retro", "23-62", "michael", "CC(=O)C(C(=O)OCC)CCC(=O)c1ccccc1 CC(=O)CCCC(C)=O CCOC(=O)C(CCC#N)C(=O)OCC CC([N+](=O)[O-])CCC(=O)OCC CCOC(=O)C(CC[N+](=O)[O-])C(=O)OCC O=C1CC(C[N+](=O)[O-])CCC1")
batch("retro", "14-40", "diels", "O=C1OC(=O)C2CC=CCC12 N#CC1CC2C=CC1C2 O=C1C2CC=CCC2C(=O)C2CC=CCC12 COC(=O)C1=CCC=CC1")
add("retro", "23-56", "aldol", "O=C/C=C/c1ccccc1")
add("retro", "19-59d", "grignard", "OC(c1ccccc1)c1ccccc1")

def routes(case, start, ends):
    for letter, target in zip("abcdefghij", ends.split()):
        add("multistep", case+letter, "route", start, target)


routes("17-47", "OCCc1ccccc1", "C=Cc1ccccc1 O=CCc1ccccc1 O=C(O)Cc1ccccc1 O=C(O)c1ccccc1 CCc1ccccc1 O=Cc1ccccc1 CC(O)c1ccccc1 BrCCc1ccccc1")
routes("17-48", "CC(O)c1ccccc1", "CC(=O)c1ccccc1 OCc1ccccc1 O=C(O)c1cccc(Br)c1 CC(CO)c1ccccc1")
for letter, target in zip("bcd", ["C1=CCCC1","CC1(O)CCCC1","C[C@H]1[C@H](O)CCC1"]):
    add("multistep", "17-49"+letter, "route", "OC1CCCC1", target)
routes("21-52", "CCCC(=O)O", "CCCCO CCCC=O CCCCBr CCCCC#N C=CCC CNC(=O)CCCC CCCC(=O)CC CCCCc1ccccc1 CCCC#N")
routes("19-60", "CC(=O)CCC=O", "CC(=O)CCCO CC(O)CCC=O")
routes("19-64", "O=C1CCCCC1", "CC1=CCCCC1 O=C1C(c2ccccc2)CCCC1 O[C@H]1[C@@H](O)CCCC1 OC1(C2CCCCC2)CCCCC1")

batch("enolate", "22-37", "sites", "CCC(C)C(C)=O O=C1CC(=O)CC1 OCCC(=O)C#CC COC(=O)c1ccccc1CC#N ClC(=O)C1CCCC1 CCC(=O)C(C)=C")
add("enolate","22-42a","product","O=C(O)C1(C(=O)O)CCCCC1","malonic acid derivative decarboxylation")
add("enolate","22-42b","product","O=C1CC(=O)CC1","ketone alpha methylation")
add("enolate","22-42c","product","CCCC(=O)O","Hell-Volhard-Zelinsky reaction")
add("enolate","22-42d","product","CC(=O)c1ccccc1","haloform cleavage")
add("enolate","23-29b","product","COC(=O)Cc1ccccc1","Claisen condensation","COC(=O)Cc1ccccc1")
add("enolate","23-30a","product","CCOC(=O)CC#N","Michael addition","C/C=C/C(C)=O")
add("enolate","23-30b","product","CC(=O)CC(=O)OCC","Michael addition","C=CC(=O)OCC")
add("enolate","23-50","product","O=CCCCCC=O","intramolecular aldol")
add("enolate","23-51","product","CC(=O)CCC(=O)CC","intramolecular aldol")
for letter, s in zip("abcdef", "CC(C)(C)C=O O=C1CCC1 O=C(c1ccccc1)c1ccccc1 CCC(=O)CC CCCCCCCCCC=O O=C/C=C/c1ccccc1".split()):
    add("enolate","23-48"+letter,"product",s,"aldol addition",s)
for letter, pair in zip("abcd", ["CCOC(=O)C CCOC(=O)CC", "CCOC(=O)Cc1ccccc1 CCOC(=O)c1ccccc1", "O=C1CCCCC1 CCOC(=O)C(=O)OCC", "CCOC(=O)C O=Cc1ccccc1"]):
    a, b = pair.split()
    add("enolate","23-58"+letter,"product",a,"Claisen condensation",b)

reactions("advanced", "14-27", "C1=CC=CCC1", "Br2;reductive ozonolysis;HCl;DCl;Diels-Alder:C=CC(C)=O;dihydroxylation")
add("advanced", "14-30", "product", "C=C/C=C/c1ccccc1", "HCl")
for case, pair in {
    "31a": "C1=CC=CC1 O=C1OC(=O)C=C1", "31b": "C1=CC=CCC1 O=C1C=CC(=O)C=C1",
    "33": "C=C/C=C/c1ccccc1 COC(=O)/C=C/C(=O)OC", "36": "C=C(C)C=C C=CC(=O)OCC",
    "41": "C/C=C/C=C/C O=C1C=CC1",
}.items():
    a,b = pair.split()
    add("advanced", "14-"+case, "product", a, "Diels-Alder", b)
for part, family, electrons, mode in [
    ("22","electrocyclic",4,"photochemical"), ("23","electrocyclic",6,"thermal"),
    ("24","electrocyclic",8,"thermal"), ("30","sigmatropic",10,"thermal"),
    ("35a","sigmatropic",6,"photochemical"), ("35b","cycloaddition",10,"thermal"),
    ("35c","sigmatropic",8,"thermal"), ("35d","cycloaddition",8,"photochemical"),
]:
    add("advanced", "30-"+part, "symmetry", family, electrons, mode)
