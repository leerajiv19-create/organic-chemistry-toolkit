"""Conjugate attack, proton sources and explicit alternatives for an isolated alkene."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("reagent,branch,steps", [
    ("MeNH2", "NC", 3),
    ("Me2NH", "N(C)C", 3),
    ("Me2CuLi then H3O+", "C", 2),
])
def test_conjugation_remote_stereo_and_enolate(reagent, branch, steps):
    start = "C=C(C)[C@H]1CC=C(C)C(=O)C1"
    expected = Chem.CanonSmiles(f"C=C(C)[C@H]1CC({branch})C(C)C(=O)C1")
    report = kit.predict_reaction(start, reagent)
    assert report["candidates"].products.tolist() == [(expected,)]
    assert not report["favored_groups"] and not report["minor_groups"]
    check, = report["audit"]["independent"]
    assert check["unassigned"] == 2 and check["status"] != "fail"
    assert check["net_balance"] == check["mechanism"] == check["skeleton"] == "pass"
    replay = kit.generate_mechanism(start, reagent, show=False)["steps"]
    assert len(replay) == steps and set(replay.independent_electrons) == {"pass"}
    assert "[O-]" in replay.iloc[0].after
    if steps == 3:
        assert "[N+]" in replay.iloc[0].after
        assert "acid chloride" not in " ".join(report["notes"])
    else:
        assert "[Cu]" in replay.iloc[0].after
        assert "not specified" not in " ".join(report["notes"])


def test_one_alkyl_transfer_and_workup_assumption():
    r = kit.predict_reaction("CC(=O)C=C", "Gilman", second="CC[Cu-]CC")
    assert r["candidates"].products.tolist() == [("CCCCC(C)=O",)]
    assert "not specified" in " ".join(r["notes"])
    assert r["audit"]["independent"][0]["net_balance"] == "pass"
    assert kit.predict_reaction("CC(=O)C=C", "Me2CuLi", "water")["candidates"].empty


@pytest.mark.parametrize("key,partner", [
    ("aza-Michael", "CN(C)C"), ("aza-Michael", "CNC(=O)C"),
    ("aza-Michael", "NCCN"), ("Gilman then H3O+", "C[Cu-]CC"),
    ("Gilman then H3O+", "C[Cu]C"),
])
def test_reject_unverified_donors(key, partner):
    assert kit.predict_reaction("O=C1C=CCCC1", key, second=partner)["candidates"].empty


@pytest.mark.parametrize("start", ["CC(=O)CC=C", "COC(=O)C=C", "O=CC=C", "O=C(C=C)C=C", "CC(=O)C=CC=C"])
def test_require_single_enone(start):
    assert kit.predict_reaction(start, "aza-Michael", second="CN")["candidates"].empty
    assert not kit.reaction_outcomes(start, "aza-Michael addition", "CN")["outcomes"]


def test_aza_michael_reverse_requires_correct_amine_stock():
    enone = "O=C1C=CCCC1"
    target = "CN(C)C1CCCC(=O)C1"
    for donor in ("CNC", "CN"):
        plan = kit.plan_retrosynthesis(target, [enone, donor], carbon_stock=True, forward_depth=0,
                                       max_steps=1, show=False)
        assert bool(plan["found"]) == (donor == "CNC")
        if plan["found"]:
            assert plan["steps"].reaction.tolist() == ["aza-Michael addition"]
