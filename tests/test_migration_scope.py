import organic_chemistry_toolkit as k
from rdkit import Chem


def products(substrate, name):
    return {p for p, in k.reaction_outcomes(substrate, name + " rearrangement")["outcomes"]}


def test_beckmann_uses_anti_group_not_carbon_priority_or_smiles_order():
    methyl = "CNC(=O)c1ccccc1"
    phenyl = "CC(=O)Nc1ccccc1"
    for s in ("C/C(=N/O)c1ccccc1", "O/N=C(/C)c1ccccc1", "C/C(=N/OS(C)(=O)=O)c1ccccc1"):
        assert products(s, "Beckmann") == {methyl}
    assert products("C/C(=N\\O)c1ccccc1", "Beckmann") == {phenyl}
    assert products("CC(=NO)c1ccccc1", "Beckmann") == {methyl, phenyl}
    assert products("ON=C1CCCCC1", "Beckmann") == {"O=C1CCCCCN1"}
    for s in ("CC=NO", "CC(=NOC)C", "CC(=NN)C"):
        assert not products(s, "Beckmann")


def test_carbon_migration_scope_and_curtius_endpoint():
    assert products("CC(C)(O)C(C)(C)O", "pinacol") == {"CC(=O)C(C)(C)C"}
    assert not products("OC(O)(C)C(O)(C)C", "pinacol")
    assert not products("OCCO", "pinacol")
    assert products("C[C@H](Cl)C(=O)N=[N+]=[N-]", "Curtius") == {"C[C@H](Cl)N=C=O"}
    assert not products("CCN=[N+]=[N-]", "Curtius")


def test_internal_opening_inverts_only_attacked_carbon():
    s = "C[C@H]1[C@H](CC)O1"
    report = k.predict_reaction(s, "NaCN")
    assert report["favored"] is None
    expected = ("C[C@@H](C#N)[C@H](CC)O", "C[C@H](O)[C@@H](CC)C#N")
    assert set(report["candidates"].products) == {(Chem.CanonSmiles(x),) for x in expected}
    assert k.predict_reaction("CC1(C)OC1(C)C", "NaCN")["candidates"].empty
    assert k.predict_reaction("CC1CO1", "NaN3")["candidates"].products.tolist() == [("CC(O)CN=[N+]=[N-]",)]


def test_planar_enolate_drops_only_the_reacting_tag():
    for tag in ("@", "@@"):
        start = f"O=C1[C{tag}H](c2ccccc2)O[C@H](C(C)(C)C)O1"
        expected = "O=C1C(c2ccccc2)(CCC)O[C@H](C(C)(C)C)O1"
        assert k.reaction_outcomes(start, "enolate alkylation", "CCCBr")["outcomes"] == [
            (Chem.CanonSmiles(expected),)
        ]


def test_thermal_opening_relates_both_alkene_geometries():
    def geometries(s):
        rows = k.reaction_outcomes(s, "4pi ring opening")["outcomes"]
        return {tuple(str(b.GetStereo()) for b in Chem.MolFromSmiles(p).GetBonds()
                      if b.GetBondType() == Chem.BondType.DOUBLE) for p, in rows}

    e, z = "STEREOE", "STEREOZ"
    assert geometries("C[C@H]1C=C[C@H]1CC") == {(e, z), (z, e)}
    assert geometries("C[C@H]1C=C[C@@H]1CC") == {(e, e), (z, z)}
    assert geometries("CC1C=CC1CC") == {("STEREONONE", "STEREONONE")}


def test_acyl_stille_keeps_vinyl_geometry():
    for direction in ("/", "\\", ""):
        partner = f"C[Sn](C)(C){direction}C=C/CC" if direction else "C[Sn](C)(C)C=CCC"
        expected = f"CC(=O){direction}C=C/CC" if direction else "CC(=O)C=CCC"
        result = k.reaction_outcomes("CC(=O)Cl", "Stille coupling", partner)
        assert result["outcomes"] == [(Chem.CanonSmiles(expected),)]


def test_radical_closure_requires_radical_not_neutral_precursor():
    for mode, size in (("5-exo", 5), ("6-endo", 6)):
        op = f"{mode} radical cyclization"
        assert not k.reaction_outcomes("C=CCCCCC", op)["outcomes"]
        (p,), = k.reaction_outcomes("C=CCCC[CH]C", op)["outcomes"]
        mol = Chem.MolFromSmiles(p)
        assert len(mol.GetRingInfo().AtomRings()[0]) == size
        assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
