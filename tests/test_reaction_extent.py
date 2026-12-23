"""Extent, competing sites and stoichiometry must not imply a major product."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("start,product,intermediate", [
    ("O=CCc1ccccc1", "COC(Cc1ccccc1)OC", "COC(O)Cc1ccccc1"),
    ("CC(=O)c1ccccc1", "COC(C)(OC)c1ccccc1", "COC(O)(C)c1ccccc1"),
    ("OC(=O)C[C@H](F)C", "COC(=O)C[C@H](F)C", "COC(O)(O)C[C@H](F)C"),
])
def test_acid_methanol_intermediate_and_catalyst(start, product, intermediate):
    report = predict_reaction(start, "MeOH/H+")
    assert products(report) == {Chem.CanonSmiles(product)}
    review, = report["audit"]["independent"]
    assert review["mechanism"] == review["net_balance"] == "pass"
    steps = generate_mechanism(start, "MeOH/H+", show=False)["steps"]
    assert set(steps.independent_electrons) == {"pass"}
    assert Chem.CanonSmiles(intermediate) in Chem.CanonSmiles(steps.after.iloc[2]).split(".")
    assert sorted(Chem.CanonSmiles(steps.after.iloc[-1]).split(".")) == sorted(
        [Chem.CanonSmiles(product), "[OH3+]", "O"])


def products(report):
    return {s for s, in report["candidates"].products}


def test_cold_diazotization_retains_charge_and_requires_aryl_primary_amine():
    label = "HNO2/HCl"
    r = predict_reaction("COc1ccc(N)cc1", label, "water", 3)
    assert products(r) == {Chem.CanonSmiles("COc1ccc([N+]#N)cc1")}
    assert r["reagent"] == "NaNO2/HCl"
    assert r["audit"]["independent"][0]["charge_delta"] == 1
    assert not products(predict_reaction("Nc1ccccc1", label, temperature=60))
    assert not products(predict_reaction("CNc1ccccc1", label))
    assert not products(predict_reaction("NCCc1ccccc1", label))


@pytest.mark.parametrize("substrate,base,solvent,expected", [
    ("COC(=O)CC", "NaOMe", "MeOH", "COC(=O)C(C)C(=O)CC"),
    ("CC(=O)OCC", "NaOEt", "EtOH", "CCOC(=O)CC(C)=O"),
])
def test_self_claisen_tracks_both_copies_and_conditional_workup(substrate, base, solvent, expected):
    implicit = predict_reaction(substrate, base, solvent)
    explicit = predict_reaction(substrate, base + " then H3O+")
    assert products(implicit) == products(explicit) == {Chem.CanonSmiles(expected)}
    for report, assumed in ((implicit, True), (explicit, False)):
        assert not report["favored_groups"]
        changes = report["candidates"].iloc[0].changes
        assert changes["workup_assumed"] is assumed and changes["substrate_copies"] == 2
        enolate, neutral = [Chem.MolFromSmiles(s["product"]) for s in changes["steps"]]
        assert Chem.GetFormalCharge(enolate) == -1 and Chem.GetFormalCharge(neutral) == 0
        assert report["audit"]["independent"][0]["mechanism"] == "pass"
    assert not products(predict_reaction(substrate, base + " then H3O+", "water"))


def test_claisen_excludes_mismatch_and_one_alpha_h():
    for ester in ("CCOC(=O)CC", "COC(=O)C(C)C", "COC(=O)C(C)(C)C", "COC(=O)CCO"):
        assert not products(predict_reaction(ester, "NaOMe", "MeOH"))
    assert "CCOC" in products(predict_reaction("CCBr", "NaOMe", "MeOH"))


@pytest.mark.parametrize("amine,count", [("CN", 3), ("CNC", 2), ("CN(C)C", 1)])
def test_n_alkylation_stops_at_four_carbon_bonds(amine, count):
    result = predict_reaction(amine, "MeI excess/NaOH")
    assert products(result) == {"C[N+](C)(C)C"}
    changes = result["candidates"].iloc[0].changes
    assert changes["halide_equivalents"] == count
    charges = [Chem.GetFormalCharge(Chem.MolFromSmiles(step["product"])) for step in changes["steps"]]
    assert charges == [1, 0] * (count - 1) + [1]
    check, = result["audit"]["independent"]
    assert check["charge"] == check["mechanism"] == check["atoms"] == "pass"
    assert not result["favored_groups"]


def test_n_alkylation_rejects_competing_and_deactivated_nitrogens():
    for s in ("CC(N)=O", "Nc1ccccc1", "NCCN", "C[N+](C)(C)C", "C[NH3+].[Cl-]"):
        assert not products(predict_reaction(s, "EtBr excess/NaOH"))
    assert products(predict_reaction("N1CCCCC1", "EtBr excess/NaOH")) == {"CC[N+]1(CC)CCCCC1"}


def test_acid_workup_keeps_both_hydrolysis_fragments():
    for s, expected in (("COC(=O)CC", ("CCC(=O)O", "CO")),
                        ("CC(=O)N(C)C", ("CC(=O)O", "CNC"))):
        result = predict_reaction(s, "NaOH then HCl", "water")
        assert result["candidates"].products.tolist() == [expected]
        assert result["audit"]["independent"][0]["mechanism"] == "pass"
    basic, = predict_reaction("COC(=O)CC", "NaOH", "water")["candidates"].products
    assert "CCC(=O)[O-]" in basic and "CCC(=O)O" not in basic


@pytest.mark.parametrize("start,expected", [
    ("C=C", ["O=C=O", "O=C=O"]),
    ("CC=CC", ["CC(=O)O", "CC(=O)O"]),
    ("CC(C)=CCC", ["CC(C)=O", "CCC(=O)O"]),
    ("C=CCC=C", ["O=C=O", "O=C=O", "OC(=O)CC(=O)O"]),
    ("C=C[C@H](C)CC", ["O=C=O", "OC(=O)[C@H](C)CC"]),
    ("C1=CCCCC1", ["OC(=O)CCCCC(=O)O"]),
])
def test_hot_cleavage_keeps_fragment_multiplicity_and_remote_hand(start, expected):
    report = predict_reaction(start, "KMnO4/heat")
    assert report["candidates"].products.tolist() == [tuple(sorted(map(Chem.CanonSmiles, expected)))]
    check, = report["audit"]["independent"]
    assert check["atoms"] == check["mechanism"] == check["skeleton"] == "pass"
    assert check["stereo"] != "fail"


def test_permanganate_competition_and_scope():
    r = predict_reaction("C1=CCC(c2ccccc2)C1", "KMnO4/heat")
    assert products(r) == {"O=C(O)c1ccccc1", Chem.CanonSmiles("OC(=O)CC(c1ccccc1)CC(=O)O")}
    assert not r["favored_groups"]
    assert not products(predict_reaction("C=CC", "KMnO4/heat", temperature=0))
    for s in ("C=C=C", "C=CCO", "C=C.C=C", "C=CC#C"):
        assert not products(predict_reaction(s, "KMnO4/heat"))


def test_jones_requires_a_simple_endpoint_before_ranking():
    for s, answer in (("CCCO", "CCC(=O)O"), ("CCC=O", "CCC(=O)O"), ("OC1CCCCC1", "O=C1CCCCC1")):
        r = predict_reaction(s, "Jones")
        assert r["favored_groups"] == [(answer,)]
        assert r["audit"]["independent"][0]["mechanism"] == "pass"
        assert not any("competing primary" in note for note in r["notes"])
    for s in ("C=CCO", "CC(O)CCO", "CC(O)Cc1ccccc1", "OC1CC1"):
        assert not predict_reaction(s, "Jones")["favored_groups"]


def test_excess_bromine_targets_the_only_enolizable_methylene():
    reagent = "Br2 excess/NaOMe"
    r = predict_reaction("CC(C)(C)C(=O)CC", reagent, "MeOH")
    assert products(r) == {Chem.CanonSmiles("CC(C)(C)C(=O)C(Br)(Br)C")}
    first, last = r["candidates"].iloc[0].changes["steps"]
    assert first["product"] == Chem.CanonSmiles("CC(C)(C)C(=O)C(Br)C")
    assert last["product"] in products(r)
    assert r["audit"]["independent"][0]["expected_atom_delta"] == {"H": -2, "Br": 2}
    for s in ("CC(C)=O", "CCC(=O)CC", "O=C1CCCCC1", "CC(C)(C)C(=O)CCC=C"):
        assert not products(predict_reaction(s, reagent))


@pytest.mark.parametrize("substrate,conditions,expected", [
    ("CCC#C", "2 HCl", ["CCC(Cl)(Cl)C"]),
    ("C#CCC", "HBr (2 equiv)", ["CC(Br)(Br)CC"]),
    ("CC#CC", "2 equiv HBr", ["CC(Br)(Br)CC"]),
    ("CC#CCC", "excess HCl", ["CC(Cl)(Cl)CCC", "CCC(Cl)(Cl)CC"]),
])
def test_two_polar_additions(substrate, conditions, expected):
    report = predict_reaction(substrate, conditions)
    assert products(report) == set(map(Chem.CanonSmiles, expected))
    assert not report["favored_groups"]
    for row, check in zip(report["candidates"].itertuples(), report["audit"]["independent"]):
        vinyl, final = row.changes["steps"]
        assert Chem.MolFromSmiles(vinyl["product"]).HasSubstructMatch(Chem.MolFromSmarts("C=C[Cl,Br]"))
        assert final["product"] == row.products[0]
        assert check["mechanism"] == check["atoms"] == "pass"


@pytest.mark.parametrize("substrate,solvent", [
    ("C=CCC#C", ""), ("C#CC#C", ""), ("C#CCO", ""), ("C#CCC", "water"), ("C#CCC", "ROOR")
])
def test_double_addition_excludes_unmodeled_competition(substrate, solvent):
    assert not products(predict_reaction(substrate, "2 HBr", solvent))


def test_excess_is_distinct_from_unspecified_hydrogen_supply():
    substrate = "C#CC/C=C/c1ccccc1"
    unspecified = predict_reaction(substrate, "H2/Pd")
    full = predict_reaction(substrate, "excess H2/Pd/C")
    assert products(full) == {"CCCCCc1ccccc1"}
    assert products(full) < products(unspecified)
    assert not unspecified["favored_groups"]
    assert full["candidates"].iloc[0].changes["H2_equivalents"] == 3
    assert full["audit"]["independent"][0]["expected_atom_delta"] == {"H": 6}
    assert not products(predict_reaction("C=C=C", "H2/Pd-C (excess)"))
    assert not products(predict_reaction("C=CC=CC=O", "H2/Pd-C (excess)"))


def test_exhaustive_hydrogenation_keeps_ketone_and_remote_hand():
    r = predict_reaction("C#C[C@H](C)CC=CCC(C)=O", "H2/Pd-C (excess)")
    assert products(r) == {Chem.CanonSmiles("CC[C@H](C)CCCCC(C)=O")}
    assert r["audit"]["independent"][0]["stereo"] == "pass"


def test_syn_reduction_correlates_faces_without_inventing_initial_geometry():
    reagent = "H2/Pd-C (excess)"
    opposite = products(predict_reaction("CC/C(C)=C(C)/CC", reagent))
    together = products(predict_reaction(r"CC/C(C)=C(C)\CC", reagent))
    assert len(opposite) == 2 and len(together) == 1 and opposite.isdisjoint(together)
    assert products(predict_reaction("CCC(C)=C(C)CC", reagent)) == {"CCC(C)C(C)CC"}
    assert products(predict_reaction("CC1=C(C)CCCC1", reagent)) == {
        Chem.CanonSmiles("C[C@@H]1CCCC[C@@H]1C")}
    assert products(predict_reaction("C#CCC=C", "H2/Pd", product_formula="C5H12")) == {"CCCCC"}


@pytest.mark.parametrize("metal", ["Pt", "Pd"])
def test_ring_faces_survive_exocyclic_first_input_order(metal):
    expected = {Chem.CanonSmiles(f"CC[C{face}H]1C[C@@H](C)[C@@H](C)C1") for face in ("@", "@@")}
    assert len(expected) == 2
    for start in ("CC=C1CC(C)=C(C)C1", "CC1=C(C)CC(=CC)C1"):
        answer = predict_reaction(start, f"excess hydrogen, {metal}(0)")
        assert products(answer) == expected
        assert all(row["H2_equivalents"] == 2 for row in answer["candidates"].changes)


def test_grignard_consumption_requires_explicit_scope():
    acid = "O=CCCC(=O)O"
    r = predict_reaction(acid, "1 equiv EtMgBr", "dry THF")
    assert products(r) == {"O=CCCC(=O)[O-]"}
    assert r["audit"]["independent"][0]["mechanism"] == "pass"
    rest = r["candidates"].iloc[0].changes["other_fragments"]
    assert set(rest.split(".")) == {"CC", "[Mg+2]", "[Br-]"}
    assert products(predict_reaction(acid, "1 equiv Grignard", second="EtMgBr")) == products(r)
    assert not products(predict_reaction(acid, "EtMgBr"))
    assert not products(predict_reaction(acid, "1 equiv EtMgBr", "water"))
    assert not products(predict_reaction("OC(=O)CC(=O)O", "1 equiv EtMgBr"))


def test_allylic_capture_is_not_a_sole_favorite():
    r = predict_reaction("C=CC(Br)CC", "NaOAc")
    assert products(r) and not r["favored_groups"]
    assert any("transposition" in note for note in r["notes"])


def test_enolate_faces_sites_and_order_of_operations():
    label = "LDA then alkyl halide then water"
    direct = predict_reaction("O=C1CCCCC1", "LDA then ethyl bromide then water", enumerate_faces=True)
    r = predict_reaction("O=C1CCCCC1", label, second="BrCC", enumerate_faces=True)
    assert products(direct) == products(r) == {Chem.CanonSmiles(f"O=C1[C{tag}H](CC)CCCC1")
                                               for tag in ("@", "@@")}
    assert all(row["mechanism"] == "pass" for row in r["audit"]["independent"])
    sites = predict_reaction("CCC(C)=O", label, second="CCBr")
    assert len(products(sites)) == 2 and not sites["favored_groups"]
    for halide in ("CC(Br)C", "CC(C)(C)CBr", "CCBr.CI"):
        assert not products(predict_reaction("CC(C)=O", label, second=halide))
    assert not products(predict_reaction("CC(C)=O", label, second="CCBr", solvent="water"))
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction("CC(C)=O", "LDA then ethyl bromide then water", second="CI")


def test_lactone_opening_modes_and_reclosure_preserve_the_original_hand():
    start = "O=C1CC[C@H](C)O1"
    hydrolysis = predict_reaction(start, "NaOH then HCl")
    assert products(hydrolysis) == {Chem.CanonSmiles("OC(=O)CC[C@H](C)O")}
    acid, = products(hydrolysis)
    assert products(predict_reaction(acid, "H+ (cat)")) == {Chem.CanonSmiles(start)}
    reduced = predict_reaction(start, "LiAlH4", "THF")
    assert reduced["favored_groups"] == [(Chem.CanonSmiles("OCCC[C@H](C)O"),)]
    assert reduced["audit"]["independent"][0]["stereo"] == "pass"
    assert not products(predict_reaction(start, "LiAlH4", "MeOH"))
    assert not predict_reaction("O=C1CC=CCO1", "LiAlH4")["favored_groups"]
    assert not products(predict_reaction(acid, "H+ (cat)", "water"))


def test_acetal_competition_and_reversible_protection():
    for s in ("CC(=O)CC", "CCC=O"):
        protected, = products(predict_reaction(s, "MeOH/H+"))
        assert products(predict_reaction(protected, "H2O/H+")) == {Chem.CanonSmiles(s)}
    assert products(predict_reaction("CCC(=O)O", "MeOH/H+")) == {"CCC(=O)OC"}
    report = predict_reaction("O1CC(C)=CC2CCOC12", "H2O/H+")
    assert Chem.CanonSmiles(r"OC/C(C)=C\C(C=O)CCO") in products(report)
    assert not report["favored_groups"]


def test_mild_borohydride_in_excess_keeps_ordinary_ester():
    report = predict_reaction("CC(=O)CCC(=O)OC", "NaBH4 (excess)", "MeOH")
    assert products(report) == {Chem.CanonSmiles("CC(O)CCC(=O)OC")}
    assert not products(predict_reaction("CC(=O)OC", "NaBH4 (excess)"))
