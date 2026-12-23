"""Public product, provenance and abstention checks for concerted reactions."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

import organic_chemistry_toolkit as octk


def _check_origins(report, *inputs):
    expected = sorted((slot, i) for slot, s in enumerate(inputs)
                      for i in range(Chem.MolFromSmiles(s).GetNumAtoms()))
    formula = CalcMolFormula(Chem.MolFromSmiles(".".join(inputs)))
    assert report["ranked_outcomes"]
    for row in report["ranked_outcomes"]:
        origins, = row["why"]["changes"]["product_origins"]
        assert sorted(origins) == expected
        assert CalcMolFormula(Chem.MolFromSmiles(row["products"][0])) == formula


def test_cooperating_ethers_direct_to_the_beta_carbon_of_the_activated_alkene():
    diene = "CO/C=C/C(O[Si](C)(C)C)=C"
    partner = "COC(=O)C1=CCC=CC1"
    result = octk.reaction_outcomes(diene, "Diels-Alder", partner, explain=True)
    _check_origins(result, diene, partner)
    expected = "COC1C=C(O[Si](C)(C)C)CC2CC=CCC12C(=O)OC"
    assert {Chem.CanonSmiles(p, useChiral=False) for p, in result["major_outcomes"]} == {
        Chem.CanonSmiles(expected)
    }
    assert len(result["outcomes"]) > len(result["major_outcomes"]) > 1


@pytest.mark.parametrize("diene", ["C=CC=COCC", "CCOC=CC=C"])
def test_terminal_ether_gives_adjacent_substituents_in_either_input_order(diene):
    result = octk.reaction_outcomes(diene, "Diels-Alder", "C=CC=O")
    assert result["major_outcomes"] == [(Chem.CanonSmiles("CCOC1C=CCCC1C=O"),)]


@pytest.mark.parametrize("diene,partner", [
    ("C=C(C)C=C", "C=CC=O"),       # no strong donor
    ("COC=CC=COCC", "C=CC=O"),     # opposed donors
    ("COC=CC=C", "O=CC=CC(C)=O"),  # activation from both ends
    ("COC=CC=C", "C=CCC=O"),       # isolated aldehyde
])
def test_no_polar_ranking_without_clear_complementarity(diene, partner):
    result = octk.reaction_outcomes(diene, "Diels-Alder", partner)
    assert len(result["outcomes"]) >= 2
    assert not result["major_outcomes"]


def test_one_defined_diene_end_adds_faces_but_does_not_rank_quinone_sites():
    partner = "O=C1C=C(OC)C(=O)C(CCOCc2ccccc2)=C1"
    target = "O=C1C=C(OC)C(=O)[C@]2(CCOCc3ccccc3)[C@H]1CC=C[C@@H]2CO"
    result = octk.reaction_outcomes("C=C/C=C/CO", "Diels-Alder", partner)
    assert (Chem.CanonSmiles(target),) in result["outcomes"]
    assert not result["major_outcomes"]
    unknown = octk.reaction_outcomes("C=CC=CCO", "Diels-Alder", partner)
    assert set(unknown["outcomes"]) < set(result["outcomes"])
    assert (Chem.CanonSmiles(target),) not in unknown["outcomes"]


@pytest.mark.parametrize("diene,partner", [
    ("CC/C=C/C=C", "C=C(C)C(=O)OC"),
    ("C=C/C=C/CC", "COC(=O)C(C)=C"),
])
def test_single_diene_end_and_terminal_alkene_faces(diene, partner):
    expected = {(Chem.CanonSmiles(s),) for a in ("@", "@@") for b in ("@", "@@")
                for s in (f"CC[C{a}H]1C=CCC[C{b}]1(C)C(=O)OC",
                          f"CC[C{a}H]1C=CC[C{b}](C)(C(=O)OC)C1")}
    result = octk.reaction_outcomes(diene, "Diels-Alder", partner, explain=True)
    _check_origins(result, diene, partner)
    assert set(result["product_outcomes"]) == expected
    assert len(result["outcomes"]) == 10
    assert not result["major_outcomes"]
    prediction = octk.predict_reaction(diene, "heat", second=partner)
    assert set(prediction["candidates"].products) == expected
    steps = octk.generate_mechanism(diene, "Diels-Alder", second=partner, show=False)["steps"]
    assert len(steps) == 8 and steps.independent_electrons.eq("pass").all()


def test_single_diene_end_distinguishes_symmetric_and_unspecified_inputs():
    for partner, count in [("C=C", 2), ("C=C(C)C", 4)]:
        result = octk.reaction_outcomes("C=C/C=C/C", "Diels-Alder", partner)
        assert len(result["product_outcomes"]) == count
        assert all("@" in s for s, in result["product_outcomes"])
    unknown = octk.reaction_outcomes("C=CC=CC", "Diels-Alder", "C=CC=O")
    assert all("@" not in s for s, in unknown["product_outcomes"])


def test_ketene_acetal_replay_and_explicit_geometry_comparison():
    substrate = "C=C(OCC)OC(C(C)C)C=C(C)C"
    unspecified = Chem.CanonSmiles("CCOC(=O)CC(C)(C)C=CC(C)C")
    trans = Chem.CanonSmiles("CCOC(=O)CC(C)(C)/C=C/C(C)C")
    cis = Chem.CanonSmiles(r"CCOC(=O)CC(C)(C)/C=C\C(C)C")
    result = octk.reaction_outcomes(substrate, "Claisen rearrangement")
    assert result["outcomes"] == [(unspecified,)]
    row, = result["ranked_outcomes"]
    assert row["geometry_options"] == (trans, cis)
    assert row["claisen_tendency"] == "E"
    explicit = octk.reaction_outcomes(substrate, "Claisen rearrangement",
                                     enumerate_faces=True, explain=True)
    assert set(explicit["outcomes"]) == {(trans,), (cis,), (unspecified,)}
    _check_origins(explicit, substrate)


@pytest.mark.parametrize("substrate", ["C=COCC=C", "C=COC1CCCCC1=C", "C=COC(C)(C)C=C"])
def test_no_claisen_ez_for_terminal_ring_or_trisubstituted_product(substrate):
    result = octk.reaction_outcomes(substrate, "Claisen rearrangement", enumerate_faces=True)
    assert result["outcomes"]
    for row in result["ranked_outcomes"]:
        assert not row.get("geometry_options")
        assert not row.get("claisen_tendency")


def test_claisen_preserves_remote_stereo_and_does_not_rank_ordinary_ethers():
    substrate = "C=COC(C[C@H](F)C)C=C"
    result = octk.reaction_outcomes(substrate, "Claisen rearrangement", enumerate_faces=True)
    expected = ["O=CCC" + bond + "C[C@H](F)C" for bond in ("C=C", "/C=C/", "/C=C\\")]
    assert set(result["outcomes"]) == {(Chem.CanonSmiles(s),) for s in expected}
    assert not any(row.get("claisen_tendency") for row in result["ranked_outcomes"])


def test_azonine_thermal_disrotation_is_cis_only():
    substrate = "CCOC(=O)N1C=CC=CC=CC=C1"
    result = octk.reaction_outcomes(substrate, "thermal 6pi closure", explain=True)
    assert set(result["outcomes"]) == {
        (Chem.CanonSmiles(f"CCOC(=O)N1C=C[C{a}H]2C=CC=C[C{b}H]12"),)
        for a, b in [("@", "@@"), ("@@", "@")]
    }
    _check_origins(result, substrate)
    assert not octk.reaction_outcomes(substrate, "photochemical 6pi closure")["outcomes"]
    assert not octk.reaction_outcomes("c1ccccc1", "thermal 6pi closure")["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_cis_arylvinylcyclopropane_cope_stops_before_rearomatization(tag):
    substrate = f"Oc1cccc([C{tag}H]2C[C{tag}H]2C=C)c1"
    result = octk.reaction_outcomes(substrate, "Cope rearrangement", explain=True)
    _check_origins(result, substrate)
    assert (Chem.CanonSmiles("OC1=CC=CC2=CCC=CCC12"),) in result["outcomes"]
    assert len(result["outcomes"]) == 2
    assert not result["major_outcomes"]
    for unsupported in ("Oc1cccc([C@H]2C[C@@H]2C=C)c1", "Oc1cccc(C2CC2C=C)c1"):
        assert not octk.reaction_outcomes(unsupported, "Cope rearrangement")["outcomes"]
