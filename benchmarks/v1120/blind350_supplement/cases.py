"""Ordered (before opening solutions) with reserves in each topic."""

needed = dict(acid=1, substitution=13, unsaturated=4, stereo=8, aromatic=1,
              carbonyl=3, enolate=4, organometallic=2, multistep=4, retro=4)
cases = {}


def group(topic, task, requests):
    for k, args in requests.items():
        if k in cases:
            raise ValueError(k)
        cases[k] = [topic, task, *args.split()]


group("acid", "basic_atom", {"W24.33": "CN(C)c1ccncc1"})
group("acid", "acid", {"W25.31": "CC(=O)N(C)C CC(=O)N"})
group("stereo", "ez", {
    "M7.46a": r"OC/C(C)=C\C",
    "M7.46b": r"O=C(O)/C(Cl)=C/OC",
    "M7.46c": r"N#C/C(CC)=C(CO)\C",
    "M7.46d": r"COC(=O)/C(C(=O)O)=C(CC)\C=C",
    "M7.47b": r"C/C=C(CC(C)C)/CC=C",
    "M7.47c": r"Br/C=C(CNC)\CN",
    "M7.47d": r"N#C/C(CN(C)C)=C(CC)\C",
    "M7.47f": r"OC/C(COC)=C(C(C)=O)\C(=O)O",
    "M7.53a": r"CN(C)CCOc1ccc(/C(c2ccccc2)=C(CC)\c2ccccc2)cc1",
    "M7.53b": r"CCN(CC)CCOc1ccc(/C(c2ccccc2)=C(c2ccccc2)\Cl)cc1",
})
group("unsaturated", "product", {
    "M7.57a":"CCC=C(C)CC H2O/H+",
    "M7.57b":"CCC1=CCCC1 HBr",
    "M7.57c":"CC1C=CCCC1 HBr",
    "M7.57d":"C=CCCCC=C HCl",
    "M7.58b":"C1CCC2=CCCCC2C1 HBr",
    "M7.58c":"CC=CC(C)C HBr",
    "M7.59c":"CC(C)CC=C H2O/H+",
})
group("aromatic", "product", {"W24.31":"CC(=O)Oc1ccccc1 CH3COCl/AlCl3",
                              "W24.7.2B":"Oc1ccccc1 Ac2O/AlCl3"})
group("substitution", "product", {
    "F24.6.1A":"CCC[C@H](C)[C@@H](Br)CC KOtBu",
    "F24.6.1B":"CCC[C@H](C)[C@@H](Br)CC NaOMe",
    "F24.6.2A":"CC[C@H]1C[C@@H](C)[C@H](O)CC1 HBr",
    "F24.6.2B":"NCCCO amine_alkylation CI",
    "F23.7A":"CCC[C@H](C)[C@@H](O)CC alcohol_to_chloride",
    "F23.7B":"CCC[C@H](C)[C@@H](O)CC HCl",
    "F23.7D":"CC[C@@H](C)CCBr NaCN",
    "F25.6.1A":"CCC[C@@H](Br)C KOtBu",
    "F25.6.1B":"CCC[C@@H](Br)C NaOMe",
    "M18.25a":"CCCO Williamson_ether_synthesis CCCBr",
    "M18.25b":"OC1CCCC1 Williamson_ether_synthesis COS(=O)(=O)c1ccc(C)cc1",
    "M18.27b":"CCC1CO1 epoxide_bromide_opening",
    "M18.28a":"CC12CCCC1O2 epoxide_bromide_opening",
    "M18.28b":"CC1OC12CCCCC2 epoxide_hydrolysis",
    "M10.22b":"CCCCO alcohol_to_chloride",
    "M18.24a":"CCOC(C)(C)C HBr",
    "M18.24b":"CC(C)(C)Oc1ccccc1 HBr",
    "M18.56a":"CC(C)COc1ccccc1 HBr",
})
group("organometallic", "product", {
    "M10.46b":"Cc1cccc(C)c1Br Suzuki_coupling OB(O)c1c(OC)cccc1OC",
    "M10.22g":"CCCCBr Gilman_substitution C[Cu-]C",
    "M18.27a":"C[Mg]Br Grignard_epoxide_opening CC12CCCCC1O2",
    "M10.46a":"O=C(O)c1ccc(Br)cc1 Suzuki_coupling OB(O)c1ccccc1",
})
group("carbonyl", "product", {
    "M26.40a":"CC(C)[C@H](N)C(=O)O ethyl_ester_formation",
    "M26.40b":"CC(C)[C@H](N)C(=O)O Boc_amine_protection",
    "M26.40d":"CC(=O)O amide_formation CC(C)[C@H](N)C(=O)O",
})
group("carbonyl", "cut", {
    "M26.37a":"CSCC[C@H](N)C(=O)O",
    "M26.37b":"CC[C@H](C)[C@H](N)C(=O)O",
})
group("enolate", "alpha", {
    "W24.1":"O=Cc1ccccc1 O=C1CCCC1 CC(C)CC=O",
    "W25.1":"CC(=O)c1ccccc1 O=C1CCCC1 CC(=O)CC(C)=O",
})
group("enolate", "product", {"F22.7i":"CCC=O enolate_alkylation CCCI",
                             "W25.7.2A":"CCOC(=O)CCCCC(=O)OCC NaOEt"})
group("enolate", "cut", {"W23.23":"CC(=O)C1CCCC1"})
group("multistep", "route", {
    "F24.7A":"CCC[C@H](O)C CCC[C@@H](OC)C",
    "F24.7B":"CC1CCCCC1 C=C1CCCCC1",
    "F25.7B":"CC1CCCCC1O C=C1CCCCC1",
    "F25.7C":"C1CCCCC1 ClC1C=CCCC1",
    "F23.6B":"CC(C)CCCCCl CC1(C)CCCCO1",
    "F22.6A":"CC(C)CC C=C(C)CC",
    "M18.45d":"C#CCCCC CCCCCCOC",
    "M18.45e":"C#CCCCC CCCCC(C)OC",
})
group("retro", "cut", {
    "M10.43a":"COc1ccc(-c2cc(OC)ccc2C(=O)OC)cc1",
    "M10.43b":"Cc1ccc(-c2ccc(N)cc2)cc1",
    "M10.43c":"COc1cc(-c2ccc3c(c2)OCO3)cc(OC)c1OC",
    "M18.40b":"CC(C)Oc1ccccc1",
    "M18.40d":"CC(C)(C)OC1CCCC1",
    "M18.40e":"CO[C@H]1[C@H](OC)CCCC1",
})
for row in cases.values():
    if row[1] == "product":
        row[3] = row[3].replace("_"," ")
