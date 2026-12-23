"""Mechanistic controls, independent of the scored textbook sample."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("substrate", ["C[C@H](Br)CC", "Br[C@@H](C)CC", "CC[C@@H](Br)C"])
def test_new_donor_graph_inverts_and_replays_in_any_atom_order(substrate):
    reagent = "[K+].CC(C)C[S-]"
    report = kit.predict_reaction(substrate, reagent)
    row, = report["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles("C[C@@H](SCC(C)C)CC"),)
    assert "backside inversion confirmed" in row.verification
    steps = kit.generate_mechanism(substrate, reagent, show=False)["steps"]
    assert steps.verified.tolist() == [True]
    assert "[Br-]" in steps.after.iloc[0]
    assert row.products[0] in steps.after.iloc[0].split(".")


def test_alkoxide_competition_tracks_bulk_and_temperature():
    s = "CC(Br)CC"
    first = kit.predict_reaction(s, "CCCC[O-]")
    assert not first["favored_groups"] and first["preferred_elimination"] == [("CC=CC",)]
    assert kit.predict_reaction(s, "CCCC[O-]", temperature=80)["favored"] == ("CC=CC",)
    assert kit.predict_reaction(s, "CCC(C)(C)[O-]")["favored"] == ("C=CCC",)
    assert kit.predict_reaction("CC(C)(C)CBr", "CCCC[O-]")["candidates"].empty
    assert kit.predict_reaction("CCBr", "CCCC[O-]", "water")["candidates"].empty
    assert kit.predict_reaction("CCBr", "CCCC[O-]")["favored"] == ("CCCCOCC",)
    assert kit.predict_reaction("CCBr", "CCCC[O-]", product_formula="C2H4")["favored"] is None
    with pytest.raises(ValueError, match="Partner"):
        kit.predict_reaction("CCBr", "CCCC[O-]", second="[O-]C")
    assert kit.solve_synthesis_puzzle(["CCBr", "CCCCOCC"], ["[Na+].CCCC[O-]"])["status"] == "one match"


def test_anion_anti_elimination_is_not_a_cartesian_product_of_geometries():
    for tag, expected in [("@", "C/C=C(/C)CC"), ("@@", r"C/C=C(\C)CC")]:
        substrate = f"C[C@H](Br)[C{tag}H](C)CC"
        report = kit.predict_reaction(substrate, "CCCC[O-]")
        assert report["preferred_elimination"] == [(expected,)]
        flow = kit.generate_mechanism(substrate, "CCCC[O-]", show=False)
        assert len(flow["steps"]) == 3 and flow["steps"].verified.all()


@pytest.mark.parametrize("s,medium", [("O=CCCO", "THF"), ("C#CCCC=O", "ether"),
                                      ("CC=O", "acetone"), ("CC=O", "isopropanol")])
def test_quench_precedes_addition(s, medium):
    report = kit.predict_reaction(s, "Grignard", medium, second="C[Mg]Br")
    assert report["reactivity"]["blocked"] and report["candidates"].empty
    assert not report["favored_groups"]


@pytest.mark.parametrize("reagent", ["NaOH", "NaOMe", "NaOEt", "KOtBu", "CCCC[O-]"])
@pytest.mark.parametrize("substrate", ["CC(Br)C(=O)Cl", "BrCCCC(=O)Cl", "CC(Cl)CC(=O)Br"])
def test_alkyl_site_profile_cannot_presume_an_acyl_halide_survives(substrate, reagent):
    result = kit.predict_reaction(substrate, reagent, temperature=80)
    assert not result["favored_groups"]
    assert any("acyl" in note.lower() for note in result["reactivity"]["blocked"])
    assert not result["candidates"].shape[0]


def test_elimination_plan_checks_base_compatibility_before_replay():
    options = dict(max_steps=1, carbon_stock=True, stock_only=True, show=False,
                   final_reaction="dehydrohalogenation")
    assert not kit.plan_retrosynthesis("C=CC(=O)Cl", ["CC(Br)C(=O)Cl"], **options)["found"]
    assert kit.plan_retrosynthesis("C=CC(=O)OC", ["CC(Br)C(=O)OC"], **options)["found"]


def test_chemical_context_not_just_a_substructure_hit():
    keto_acid = kit.predict_reaction("O=C(O)CCCC(C)=O", "NaBH4", enumerate_faces=True)
    assert len(keto_acid["candidates"]) == 2 and not keto_acid["favored_groups"]
    assert any("consumes hydride" in note for note in keto_acid["reactivity"]["cautions"])
    assert kit.predict_reaction("CCC(=O)O", "NaBH4")["candidates"].empty
    report = kit.predict_reaction("COC(=O)CCC=O", "NaBH4")
    assert report["candidates"].products.tolist() == [("COC(=O)CCCO",)]
    assert set(report["reactivity"]["features"][0]) >= {"ester", "aldehyde"}
    assert any("resonance donation" in note for note in report["notes"])
    assert not kit.predict_reaction("COCCC=O", "Grignard", "THF", second="C[Mg]Br")["candidates"].empty
    competition = kit.predict_reaction("CC(C)=Cc1ccccc1", "HBr")
    assert not competition["favored_groups"]
    assert any("opposite orientations" in note for note in competition["notes"])
