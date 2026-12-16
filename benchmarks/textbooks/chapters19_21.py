"""Selected Clayden checks. Product inclusion does not score preference or yield."""


def cases(check):
    def step(ref, start, operation, product, partner=None):
        check(ref, "guided", (start, [(operation, partner)]), product)

    # The prediction metric has no solvent argument. Supply the aqueous pathway
    # and test one trans enantiomer, without requiring exclusive regiochemistry.
    for s, p in [("CC(C)C1=CCCCC1", "CC(C)[C@]1(O)[C@H](Br)CCCC1"),
                 ("C1=CCCCCC1", "O[C@H]1[C@H](Br)CCCCC1")]:
        step("19.3", s, "alkene bromohydrin formation", p)
    step("19.4", "C1=CC=CC1", "epoxidation", "C1=C[C@H]2O[C@H]2C1")
    aryl = "c2cc(C(F)(F)F)c(Cl)cc2"
    bromide = f"N1CCC(Br)({aryl})CC1"
    check("19.5", "candidate", (f"N1CC=C({aryl})CC1", "HBr", None), bromide)
    check("19.5", "candidate", (bromide, "H2O", None), f"N1CCC(O)({aryl})CC1")
    check("19.6", "candidate", ("C1=CCCC1", "Br2", None), "Br[C@H]1[C@H](Br)CCC1")
    check("19.7", "connectivity", ("CC(C)=CCCC(C)O", "Br2", None), "CC1(C)OC(C)CCC1Br")
    check("19.7", "candidate", ("CC(C)=CCCC(C)O", "Br2", None), "CC1(C)O[C@H](C)CC[C@H]1Br")
    alkene = "C=C(C)c1ccc2ccccc2c1"
    check("19.8", "candidate", (alkene, "H2O/H+", None), "CC(C)(O)c1ccc2ccccc2c1")
    check("19.8", "connectivity", (alkene, "BH3", None), "OCC(C)c1ccc2ccccc2c1")
    # Syn delivery gives one of the S,S/R,R pair from E, and the meso diol from Z.
    check("19.8", "candidate", ("CC/C=C/CC", "OsO4", None), "CC[C@H](O)[C@@H](O)CC")
    check("19.8", "candidate", ("CC/C=C\\CC", "OsO4", None), "CC[C@H](O)[C@H](O)CC")

    # Inclusion of a drawn enol tests enumeration, not equilibrium populations.
    check("20.1", "tautomer inclusion", "CC1=CCC(=O)O1", "Cc1ccc(O)o1")
    cis = "O=C1C=CC(=O)[C@H]2C=CC=C[C@@H]12"
    check("20.1", "tautomer inclusion", cis, "Oc1ccc(O)c2ccccc12")
    check("20.1", "tautomer inclusion", cis, "O=C1C=CC(O)=C2C=CC=CC12")
    check("20.2", "tautomer inclusion", "O=C1CCCCC1", "OC1=CCCCC1")
    check("20.2", "tautomer inclusion", "CCOC(=O)C1CCCCC1=O", "CCOC(=O)C1=C(O)CCCC1")
    # Static dimethyl ether only; the diphenol spectrum averages exchanging forms.
    check("20.3", "integrals", "O=C1C=Cc2c(OC)ccc3c(OC)ccc1c23", [1, 1, 1, 1, 1, 1, 3, 3])
    check("20.4", "candidate", ("CC12CCC3(OCCO3)CC1=CCCC2", "H2O/H+", None), "CC12CCC(=O)CC1=CCCC2")
    check("20.4", "candidate", ("CC12CCC3(OCCO3)CC1=CCCC2", "H2O/H+", None), "CC12CCC(=O)C=C1CCCC2")
    check("20.4", "tautomer inclusion", "CC12CCC(=O)CC1=CCCC2", "CC12CCC(=O)C=C1CCCC2")
    step("20.4", "O=C(c1ccccc1)C1CCCC1", "ketone alpha bromination", "O=C(c1ccccc1)C1(Br)CCCC1")
    step("20.5", "O=C1CCCCC1", "ketone alpha bromination", "O=C1C(Br)CCCC1")
    for enol in ("CC(O)=CC(=O)OCC", "CC(=O)C=C(O)OCC"):
        check("20.6", "tautomer inclusion", "CC(=O)CC(=O)OCC", enol)
    check("20.6", "tautomer inclusion", "CC1(C)OC(=O)CC(=O)O1", "CC1(C)OC(O)=CC(=O)O1")
    check("20.7", "balanced", (["O=NC1(C(=O)O)CCCCC1"], ["ON=C1CCCCC1", "O=C=O"]), True)
    check("20.8", "chair", "CC(C)(O)[C@H]1CC[C@@H](C=O)CC1", ["equatorial", "axial"])
    check("20.8", "chair", "CC(C)(O)[C@H]1CC[C@H](C=O)CC1", ["equatorial", "equatorial"])

    check("21.1", "aromatic atoms", "O=C(O)c1cc2c([nH]1)-c1c(C(=O)O)cc(C(=O)O)cc1C(=O)C2=O",
          [3, 4, 5, 6, 7, 8, 9, 13, 14, 18, 19])
    nitro = "[N+](=O)[O-]"
    acid = "HNO3/H2SO4"
    for s, p in [("O=C(O)c1ccccc1", f"O=C(O)c1cccc({nitro})c1"),
                 ("CC1(C)CCC(C)(C)c2ccccc21", f"CC1(C)CCC(C)(C)c2cc({nitro})ccc21"),
                 ("CC(=O)Nc1ccc(C)cc1", f"CC(=O)Nc1ccc(C)cc1{nitro}"),
                 ("CC1(C)Cc2ccccc2O1", f"CC1(C)Cc2cc({nitro})ccc2O1")]:
        check("21.2", "candidate", (s, acid, None), p)
    for p in (f"Cc1ccccc1{nitro}", f"Cc1cccc({nitro})c1", f"Cc1ccc({nitro})cc1"):
        check("21.3", "candidate", ("Cc1ccccc1", acid, None), p)
    phenol = f"Oc1ccc({nitro})cc1"
    step("21.4", "Oc1ccccc1", "aromatic nitration", phenol)
    step("21.4", phenol, "aromatic bromination", f"Oc1ccc({nitro})cc1Br")
    for s, counts in [(f"O=[N+]([O-])c1ccc(-c2ccc({nitro})cc2)cc1", [4, 4]),
                      (f"Clc1c(Cl)cc({nitro})cc1", [1, 1, 1]),
                      (f"Fc1ccc({nitro})cc1", [2, 2])]:
        check("21.5", "integrals", s, counts)
    # Supply tert-butylbenzene for the second acylation; no CO-loss prediction.
    for s, p in [("c1ccccc1", "CC(C)(C)C(=O)c1ccccc1"),
                 ("CC(C)(C)c1ccccc1", "CC(C)(C)C(=O)c1ccc(C(C)(C)C)cc1")]:
        step("21.6", s, "Friedel-Crafts acylation", p, "CC(C)(C)C(=O)Cl")
    indoline = f"N1CCc2cc({nitro})ccc21"
    check("21.7", "candidate", ("N1CCc2ccccc21", acid, None), indoline)
    check("21.7", "formula", indoline, "C8H8N2O2")
    check("21.7", "integrals", indoline, [1, 1, 1, 1, 2, 2])
    check("21.7", "H range", (indoline, 1, 3.68), True)
    for atom in (1, 2):
        check("21.7", "splitting", (indoline, atom), "t")
    a, b = "COc1cc2c(cc1)C(C)(C)CC2", "COc1cccc2c1C(C)(C)CC2"
    step("21.8", a, "aromatic bromination", "COc1cc2c(cc1Br)C(C)(C)CC2")
    step("21.8", b, "aromatic bromination", "COc1c(Br)ccc2c1C(C)(C)CC2")
    step("21.8", b, "aromatic bromination", "COc1ccc(Br)c2c1C(C)(C)CC2")
    check("21.9", "balanced", (["O=C1C(Br)=CC(Br)(Br)C=C1Br", "CN(C)c1cccc(C(F)(F)F)c1"],
                              ["Oc1c(Br)cc(Br)cc1Br", "CN(C)c1ccc(Br)c(C(F)(F)F)c1"]), True)
    for operations, product in [
        (["Friedel-Crafts acetylation", "aromatic nitration", "aromatic nitro reduction"], "CC(=O)c1cccc(N)c1"),
        (["aromatic bromination", "aromatic nitration"], f"Brc1ccc({nitro})cc1"),
        (["Friedel-Crafts propionylation", "aromatic bromination", "Clemmensen reduction"], "CCCc1cccc(Br)c1"),
    ]:
        check("21.10", "guided", ("c1ccccc1", [(op, None) for op in operations]), product)
