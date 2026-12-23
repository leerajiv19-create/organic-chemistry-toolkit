from rdkit import Chem

import organic_chemistry_toolkit as k


def test_conjugation_components_and_tautomer_display_limit():
    details = k.conjugation("C=CC=CCCC=CC=O", return_details=True)
    assert details["systems"] == [[0, 1, 2, 3], [6, 7, 8, 9]]
    assert k.conjugation("CC=C", return_details=True)["systems"] == []
    assert k.conjugation("CC=C").size == (500, 400)
    forms = k.tautomers("O=c1cccc[nH]1", max_display=1, return_details=True)
    assert {"O=c1cccc[nH]1", "Oc1ccccn1"} <= set(forms["smiles"])


def test_fused_ring_scope_and_charge():
    for s, expected in [("c1ccc2[nH]ccc2c1", "aromatic"), ("C1CCC2CCCCC2C1", "unresolved"),
                        ("c1ccccc1-c1ccccc1", "unresolved"), ("[CH-]1C=CC=C[CH-]C=C1", "aromatic"),
                        ("C1=CC=CC=CC=C1", "nonaromatic")]:
        assert k.aromaticity(s, return_details=True)["classification"] == expected


def test_ten_carbon_circuits_from_drawings():
    combined = k.aromaticity("C1C=CC=C=CC=CC=C1.C12C=CC=CC=2C=CC=C1.C12C=CC=CC2C=CC=C1",
                             return_details=True)
    assert [part["classification"] for part in combined["components"]] == [
        "nonaromatic", "aromatic", "nonaromatic"]
    assert combined["aromatic_atoms"] == list(range(10, 20))
    for smiles, label, clue in [
        ("C1C=CC=C=CC=CC=C1", "nonaromatic", "C=C=C"),
        ("C1=CC2=C(C=C1)C=CC=C2", "aromatic", "10 π"),
        ("C1=CC2C(C=C1)C=CC=C2", "nonaromatic", "sp³"),
    ]:
        mol = Chem.MolFromSmiles(smiles)
        for structure in (mol, Chem.RenumberAtoms(mol, list(reversed(range(10))))):
            result = k.aromaticity(structure, return_details=True)
            assert result["classification"] == label and clue in result["reason"]
    # A saturated ring fused to benzene does not break the benzene circuit.
    mixed = k.aromaticity("c1ccc2c(c1)CC=CC2", return_details=True)
    assert len(mixed["aromatic_atoms"]) == 6 and mixed["classification"] != "nonaromatic"


def test_enolate_equivalence_needs_symmetry():
    for s in ["CC(=O)C=C([O-])C", "CC([O-])=CC(C)=O"]:
        table = k.predict_c_nmr(s)
        assert sorted(table.C) == [1, 2, 2]
        assert table.C.sum() == 5
    assert len(k.predict_c_nmr("CC(=O)C=C([O-])CC")) == 6
    assert len(k.predict_c_nmr("[13CH3]C(=O)C=C([O-])C")) == 5


def test_amidine_and_phenol_limits():
    assert k.basic_sites("CC(=N)N").atom.tolist() == [2]
    assert k.basic_sites("CC(=O)N").empty
    assert k.acidic_sites("Oc1ccc([N+](=O)[O-])cc1").iloc[0].midpoint < 8
    assert k.acidic_sites("Oc1cccc([N+](=O)[O-])c1").iloc[0].class_name == "phenol"


def test_lactone_workup_tracks_ring_oxygen_and_both_donors():
    row, = k.predict_reaction("O=C1OCCC1", "Grignard", second="CC[Mg]Br")["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles("OCCCC(O)(CC)CC"),)
    first = row.changes["acyl substitution"]
    second = row.changes["second addition"]
    product = Chem.MolFromSmiles(row.products[0])
    origins = second["product_origins"][0]
    assert sum(slot == 1 for slot, _ in origins) == 2
    ring_o = first["product_origins"][0].index((0, 2))
    oxygen = product.GetAtomWithIdx(origins.index((0, ring_o)))
    assert oxygen.GetSymbol() == "O" and oxygen.GetTotalNumHs() == 1
    for s in ("O=C1OCC(O)C1", "O=C1OCCO1"):
        assert k.predict_reaction(s, "Grignard", second="C[Mg]Br")["candidates"].empty


def test_ketal_scope_and_aryl_ester():
    for s, expected in [("COC1(OC)CCCCC1", "O=C1CCCCC1"), ("COC(C)OC", "CC=O")]:
        assert k.reaction_outcomes(s, "dimethyl acetal hydrolysis")["outcomes"] == [(expected,)]
    assert not k.reaction_outcomes("COC(OC)(OC)C", "dimethyl acetal hydrolysis")["outcomes"]
    assert k.reaction_outcomes("CC(=O)Oc1ccccc1", "transesterification", "CCO")["outcomes"] == [("CCOC(C)=O",)]
