"""Cross-interface regression cases for the shared engine."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit import _discovery, _path_review, electron_flow


@pytest.mark.parametrize("medium", ["aqueous THF", "THF/H2O", "EtOH, 0.2 M, 90 min", "wet ether"])
def test_protic_medium_preempts_organometallic_capture(medium):
    result = kit.predict_reaction("CCC=O", "CH3MgBr", medium)
    assert result["context"]["protic"] is True
    assert result["status"] == "no prediction"
    assert not result["favored_groups"] and result["candidates"].empty
    assert any("quench" in reason for reason in result["reactivity"]["blocked"])


def test_context_reaches_arrows_and_metadata_does_not_change_solvent():
    r = kit.generate_mechanism("CCCC=C", "Br2", "water, 0.25 M, 30 min", show=False)
    assert r["context"]["duration"] == "30 min" and r["context"]["concentration"] == "0.25 M"
    assert r["context"]["protic"] and not r["steps"].empty
    assert all("O" in group[0] for group in r["candidates"].products)
    with pytest.raises(ValueError, match="duration"):
        kit.predict_reaction("CC=C", "Br2", "water, 10 min, 1 h")


def test_acid_neutralization_and_dry_control():
    assert kit.predict_reaction("CC(Br)CCC", "NaOMe", "AcOH", 80)["candidates"].empty
    assert kit.predict_reaction("CC(Br)CCC", "NaOMe", "MeOH", 80)["favored_groups"]


@pytest.mark.parametrize("water", ["aq", "aq.", "H₂O", "water"])
def test_medium_role_depends_on_reagent(water):
    assert kit.predict_reaction("CCC=O", "EtMgBr", water)["candidates"].empty
    assert kit.predict_reaction("CC=C", "Br2", water)["favored_groups"] == kit.predict_reaction(
        "CC=C", "Br2", "water")["favored_groups"]
    assert kit.predict_reaction("CCC=O", "EtMgBr", f"{water}/THF")["candidates"].empty
    assert kit.predict_reaction("CCC=O", "NaBH4", f"{water}/THF")["candidates"].products.tolist() == [("CCCO",)]
    assert kit.predict_reaction("CC=C", "Hg(OAc)2 then NaBH4", f"THF/{water}")[
        "candidates"].products.tolist() == [("CC(C)O",)]
    assert kit.predict_reaction("CCO", "Jones", f"{water}/acetone")["favored"] == ("CC(=O)O",)
    assert kit.predict_reaction("CC(O)CCC(O)C", "H2CrO4 (excess)", f"acetone/{water}")[
        "candidates"].products.tolist() == [("CC(=O)CCC(C)=O",)]


def test_annotations_resolve_before_embedded_solvent_comparison():
    r = kit.predict_reaction("CCBr", "NaCN in DMF", "N,N-dimethylformamide, 0.2 M, 1 h")
    assert r["context"]["duration"] == "1 h" and r["context"]["components"] == ("dmf",)
    with pytest.raises(ValueError, match="Conflicting"):
        kit.predict_reaction("CCBr", "NaCN in DMF", "DMSO, 2 h")


def test_named_carbon_addition_requires_protection():
    for reaction in ("ketone phenyl addition", "ketone methyl addition", "ketone ethyl addition"):
        assert kit.reaction_outcomes("CC(=O)CCO", reaction)["blocked"]
        assert kit.reaction_outcomes("CC(=O)CCOC", reaction)["outcomes"]


def test_competition_includes_other_mechanisms():
    row = kit.plan_retrosynthesis("CC=CC", ["CC(Br)CC"], stock_only=True, max_steps=1,
                                  show=False, review_competition=True)["competition"].iloc[0]
    assert ("CCOC(C)CC",) in row.condition_alternatives
    assert row.alternative_sets == (("C=CCC",),)


def test_ring_constraint_is_local_and_does_not_exclude_ring_opening():
    assert kit.predict_reaction("BrC1CC1", "NaCN")["status"] == "no prediction"
    assert kit.predict_reaction("BrCC1CC1", "NaCN")["favored"] == ("N#CCC1CC1",)
    rows = kit.reaction_outcomes("BrC1CC1CCBr", "halide to nitrile")["ranked_outcomes"]
    assert [row["products"] for row in rows] == [("N#CCCC1CC1Br",)]
    assert not _discovery._discover("BrC1CC1.[C-]#N")["paths"]
    assert _discovery._discover("C1CO1.[OH-]")["paths"]


def test_feature_cache_never_shares_mutations_or_atom_order():
    r = kit.predict_reaction("CCBr", "NaCN")
    r["reactivity"]["features"][0].clear()
    for s, index in [("CCBr", 1), ("BrCC", 1), ("BrCCC", 1), ("CCCBr", 2)]:
        assert kit.predict_reaction(s, "NaCN")["reactivity"]["features"][0]["alkyl electrophile"][0][0] == index


@pytest.mark.parametrize("damage", ["reverse", "drop", "invalid arrow"])
def test_withhold_entire_damaged_path(monkeypatch, damage):
    original = electron_flow._path

    def corrupt(*args, **kwargs):
        steps = original(*args, **kwargs)
        if damage == "reverse":
            return steps[::-1]
        if damage == "drop":
            return steps[:-1]
        title, before, moves, after = steps[0]
        return [(title, before, (*moves, (999, 999, 0)), after), *steps[1:]]

    monkeypatch.setattr(electron_flow, "_path", corrupt)
    r = kit.generate_mechanism("CC=O", "NaBH4", show=False)
    assert r["steps"].empty and r["status"] == "no mechanism"
    assert any("withheld" in note for note in r["notes"])


def test_input_maps_do_not_erase_isotope_or_duplicate_requirement():
    r = kit.generate_mechanism("[13CH3:7]CBr", "NaOH", show=False)
    assert not r["steps"].empty and "13C" in r["steps"].iloc[0].mapped_after
    assert electron_flow._required(["CCO", "OCC"])["CCO"] == 2
    assert electron_flow._fragments(Chem.MolFromSmiles("[13CH3:7]CO")) != ["CCO"]


def test_correct_edit_wrong_mechanism_label():
    s = "CCBr.[OH-]"
    steps = _discovery._discover(s)["paths"][0]["steps"]
    steps[0]["kind"] = "epoxide opening"
    with pytest.raises(ValueError, match="epoxide"):
        _discovery._replay(s, steps)
    with pytest.raises(ValueError, match="epoxide"):
        _path_review._exam_step(steps[0])


def test_rate_and_equilibrium_limits_can_reverse(monkeypatch):
    from organic_chemistry_toolkit import analysis
    monkeypatch.setattr(analysis, "_show", lambda fig: None)
    r = kit.competing_reactions(40, 45, -5, -10)
    assert r["initial_rate_fractions"][0] > .5 > r["equilibrium_fractions"][0]
    assert r["initial_rate_fractions"] == pytest.approx(r["equilibrium_fractions"][::-1])
