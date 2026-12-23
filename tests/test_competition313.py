"""Competition, exact C–N disconnections and retained N-acyl masks."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


def _plan(goal, stock, **options):
    settings = dict(max_steps=2, max_nodes=30, forward_depth=1, first_match=True,
                    carbon_stock=True, stock_only=True, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(settings | options))


@pytest.mark.parametrize("inputs,rx,target", [
    (("CN", "ClCC(=O)Cl"), "amine alkylation", "CNCC(=O)Cl"),
    (("NCCS", "CCI"), "amine alkylation", "CCNCCS"),
    (("OCCS", "CI"), "Williamson ether synthesis", "COCCS"),
    (("NCCSC", "CI"), "amine alkylation", "CNCCSC"),
    (("CN", "BrCC(C)(C)C"), "amine alkylation", "CNCC(C)(C)C"),
    (("CCOC(=O)CCl", "CN"), "ester aminolysis", "CNC(=O)CCl"),
    (("COC(=O)c1ccc(Cl)nc1", "N"), "ester ammonolysis with explicit ammonia", "NC(=O)c1ccc(Cl)nc1"),
    (("COC(=O)c1ccc(Cl)nc1", "CN"), "ester aminolysis", "CNC(=O)c1ccc(Cl)nc1"),
])
def test_formal_event_is_not_a_selectivity_witness(inputs, rx, target):
    target = Chem.CanonSmiles(target)
    assert any(target in g for g in octk.reaction_outcomes(inputs[0], rx, *inputs[1:])["outcomes"])
    for order in (inputs, inputs[::-1]):
        assert _step(order, rx, target, "test") is None


@pytest.mark.parametrize("inputs,rx,target", [
    (("NCCO", "CCBr"), "amine alkylation", "CCNCCO"),
    (("NCCS(=O)(=O)C", "CI"), "amine alkylation", "CNCCS(=O)(=O)C"),
    (("CCOC(=O)c1ccc(Cl)cc1", "CN"), "ester aminolysis", "CNC(=O)c1ccc(Cl)cc1"),
    (("CCOC(=O)CCCl", "CN"), "ester aminolysis", "CNC(=O)CCCl"),
    (("COC(=O)c1cc(Cl)cnc1", "N"), "ester ammonolysis with explicit ammonia", "NC(=O)c1cc(Cl)cnc1"),
])
def test_unactivated_or_masked_sites(inputs, rx, target):
    assert _step(inputs, rx, Chem.CanonSmiles(target), "test")


@pytest.mark.parametrize("search", ["guided", "hybrid"])
def test_acylate_before_alkylating(search):
    stock = ["Cl[13CH2]C(=O)Cl", "N[C@H](C)CC", "CN"]
    goal = "CN[13CH2]C(=O)N[C@H](C)CC"
    plan = _plan(goal, stock, search=search)
    assert plan["steps"].reaction.tolist() == ["acid chloride aminolysis", "amine alkylation"]
    assert plan["steps"].iloc[0]["product"] == Chem.CanonSmiles("Cl[13CH2]C(=O)N[C@H](C)CC")
    for opts in (dict(max_steps=1), dict(exclude=["acid chloride aminolysis"]),
                 dict(exclude=["amine alkylation"])):
        assert not _plan(goal, stock, search=search, **opts)["found"]
    assert not _plan(goal, stock[:1] + ["N[C@@H](C)CC", "CN"], search=search)["found"]


@pytest.mark.parametrize("halide", ["Cl", "Br", "I"])
def test_exact_halide_meeting_without_forward_search(halide):
    feeds = ["[15NH]1CCCC1", "CC" + halide]
    plan = _plan("CC[15N]1CCCC1", feeds, max_steps=1, forward_depth=0)
    assert plan["steps"].reaction.tolist() == ["amine alkylation"]
    assert "CC" + halide in plan["steps"].iloc[0].inputs
    assert not _plan("CC[15N]1CCCC1", ["N1CCCC1", feeds[1]], max_steps=1, forward_depth=0)["found"]


def test_prepared_anilide_recovers_actual_acid():
    stock = ["C=Cc1ccc([15NH]C(=O)[13CH2]C)cc1"]
    goal = "CCc1ccc([15NH2])cc1"
    plan = _plan(goal, stock, final_reaction="amide hydrolysis")
    assert plan["steps"].reaction.tolist() == ["alkene hydrogenation", "amide hydrolysis"]
    assert plan["steps"].iloc[1].coproducts == (Chem.CanonSmiles("C[13CH2]C(=O)O"),)
    for opts in (dict(forward_depth=0), dict(max_steps=1), dict(exclude=["alkene hydrogenation"])):
        assert not _plan(goal, stock, final_reaction="amide hydrolysis", **opts)["found"]


def test_supply_mask_before_sulfur_alkylation():
    stock = ["CC(C)(C)OC(=O)NCCS", "CI"]
    plan = _plan("CSCCN", stock)
    assert plan["steps"].reaction.tolist() == [
        "alkanethiol alkylation with a primary halide", "Boc deprotection"]
    assert not _plan("CSCCN", stock, exclude=["Boc deprotection"])["found"]


def test_ester_survives_ring_substitution_before_ammonolysis():
    stock = ["CCOC(=O)c1ccnc(Cl)c1", "CCN", "N"]
    goal = "CCNc1cc(C(N)=O)ccn1"
    plan = _plan(goal, stock, max_steps=4)
    assert plan["steps"].reaction.tolist() == [
        "chloroazine substitution with a primary amine", "ester hydrolysis", "amide formation"]
    assert not _plan(goal, stock, max_steps=3, exclude=["ester hydrolysis"])["found"]


def test_no_selective_release_of_two_anilides():
    target = "Nc1ccc(NC(=O)CC)cc1"
    feed = "CCC(=O)Nc1ccc(NC(=O)CC)cc1"
    assert not _plan(target, [feed], max_steps=1, final_reaction="amide hydrolysis")["found"]


def test_thiourea_sulfur_competes_for_primary_halide():
    inputs = ("Oc1ccccc1", "NC(=S)NCCCBr")
    assert not _step(inputs, "phenol Williamson synthesis", "NC(=S)NCCCOc1ccccc1", "test")
