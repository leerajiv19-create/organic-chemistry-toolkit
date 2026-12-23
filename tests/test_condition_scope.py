"""Site, stage and ledger controls for the shared condition interpreter."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("face,retained", [("@", "@@"), ("@@", "@")])
def test_terminal_hydride_opening_preserves_other_center(face, retained):
    start = f"CC[C{face}H]1CO1"
    label = "1. LiAlH4, dry ether; 2. H2O"
    expected = Chem.CanonSmiles(f"CC[C{retained}H](C)O")
    result = predict_reaction(start, label)
    assert result["favored_groups"] == [(expected,)]
    review, = result["audit"]["independent"]
    assert review["stereo"] == review["net_balance"] == review["mechanism"] == "pass"
    steps = generate_mechanism(start, label, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass", "pass"]
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(expected + ".[AlH3].[OH-]")
    sites = result["candidates"].iloc[0].sites
    sites[1], sites[2] = sites[2], sites[1]
    bad, = _verify(result, [Chem.MolFromSmiles(start)])
    assert bad["mechanism"] == "fail"


def test_competing_sites_do_not_inherit_a_terminal_opening_preference():
    for start in ("CC1OC1C", "CC1OC1CC2CO2", "O=CCCC1CO1", "OCCC1CO1"):
        assert "epoxide reduction" not in predict_reaction(start, "LiAlH4")["candidates"].template.tolist()
    assert predict_reaction("CCC1CO1", "LiAlH4", solvent="water")["candidates"].empty


@pytest.mark.parametrize("start,carbonyl", [("CCC1OCCO1", "CCC=O"), ("CCCC1(C)OCCO1", "CCCC(C)=O")])
def test_ethylene_glycol_is_released_once(start, carbonyl):
    assert predict_reaction(start, "H2O/H+")["candidates"].products.tolist() == [(carbonyl,)]
    label = "heat, excess water, H3O+"
    result = predict_reaction(start, label)
    assert result["candidates"].products.tolist() == [(carbonyl, "OCCO")]
    assert result["audit"]["independent"][0]["net_balance"] == "pass"
    assert generate_mechanism(start, label, show=False)["steps"].independent_electrons.tolist() == ["pass"] * 7


def test_heat_and_cooling_are_stage_local():
    label = "Reflux the ester with aqueous potassium hydroxide, cool and acidify with cold dilute acid."
    result = predict_reaction("CCC(=O)OC", label)
    assert result["candidates"].products.tolist() == [("CCC(=O)O", "CO")]
    assert {(s["stage"], s["component"]) for s in result["context"]["stages"]} >= {(1, "reflux"), (2, "cold")}
    for bad in ("KOH(aq), reflux, cold then H3O+", "KOH(aq), reflux then cold, H3O+, NaOH",
                "HgSO4, H2O, H2SO4, heat, heat", "NaI, dry acetone, heat, reflux"):
        with pytest.raises(ValueError, match="Unsupported|Conflicting"):
            predict_reaction("CCC(=O)OC", bad)


def test_distinguish_remote_spectators_from_competing_sites():
    assert predict_reaction("C=CCCCF", "9-BBN/H2O2")["favored_groups"] == [("OCCCCCF",)]
    for start in ("C=CCF", "C=CCCCl", "C=CCCCO"):
        assert not predict_reaction(start, "9-BBN/H2O2")["favored_groups"]
    label = "NaI, dry acetone, reflux"
    exchange = predict_reaction("ClCCCOc1ccc(Br)cc1", label)
    assert exchange["candidates"].products.tolist() == [(Chem.CanonSmiles("ICCCOc1ccc(Br)cc1"),)]
    assert not exchange["favored_groups"]
    for start in ("BrCCCCl", "BrCC(C)(C)C", "ClCCCO", "Clc1ccccc1"):
        assert predict_reaction(start, label)["candidates"].empty
    assert predict_reaction("CCCCCl", "NaSMe in DMSO")["favored_groups"] == [("CCCCSC",)]
    assert not predict_reaction("CC(C)CCl", "NaSMe in DMSO")["favored_groups"]


def test_warming_is_not_a_fixed_temperature_or_a_workup():
    label = "EtMgBr in dry ether from 4 °C to room temperature for 20 min followed by water"
    result = generate_mechanism("CCCC=O", label, show=False)
    context = result["context"]
    assert context["temperature_c"] is None and context["duration"] == "20 min"
    assert context["temperature_program"] == {"stage": 1, "start_c": 4, "end": "room temperature"}
    assert [(s["stage"], s["component"]) for s in context["stages"]] == [
        (1, "dry ether"), (1, "etmgbr"), (2, "h2o")]
    assert result["steps"].independent_electrons.eq("pass").all() and len(result["steps"]) == 2
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CCCC=O", label, temperature=4)
    for bad in ("EtMgBr, THF then water, 0 °C to rt", "EtMgBr, 0 °C to rt, 25 °C then water",
                "EtMgBr, THF, -78 °C to rt then water", "DIBAL-H, 0 °C to rt", "HBr, 5 °C to rt"):
        with pytest.raises(ValueError, match="Unsupported|Conflicting"):
            predict_reaction("CCCC=O", bad)


def test_borane_favors_terminal_connectivity_without_picking_a_face():
    label = "BH3·THF, 5 °C to rt then NaOH, H2O2"
    pair = {(Chem.CanonSmiles(f"OC[C{tag}H](CC)CCC"),) for tag in ("@", "@@")}
    for start in ("C=C(CC)CCC", "CCCC(=C)CC"):
        result = predict_reaction(start, label, enumerate_faces=True)
        assert set(result["favored_groups"]) == pair
        assert not result["minor_groups"]
    assert predict_reaction("C=C(C)C", label)["favored_groups"] == [("CC(C)CO",)]
    for start in ("C=C(C)C[C@H](C)CC", "C=C(C)c1ccccc1", "C=C(C)CC=C"):
        assert not predict_reaction(start, label)["favored_groups"]


def test_late_oxidation_requires_the_stated_oxidant_and_base():
    prompt = ("The alkene is treated with borane in THF as the mixture warms from 5 °C to room temperature. "
              "After oxidation with aqueous potassium hydroxide and hydrogen peroxide, what product forms?")
    result = predict_reaction("C=CCCCC", prompt)
    assert result["favored_groups"] == [("CCCCCCO",)]
    assert result["context"]["temperature_program"]["stage"] == 1
    for wrong in ("dimethyl sulfide", "water", "hydrogen peroxide plus unknown additive"):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction("C=CCCCC", prompt.replace("hydrogen peroxide", wrong))
