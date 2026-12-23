"""Route feasibility is stricter than single-event product enumeration."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _release_options, _step


@pytest.mark.parametrize("reaction,inputs,target", [
    ("acetylide carbonyl addition", ("C#CCCCC=O", "C=O"), "OCC#CCCCC=O"),
    ("acetylide carbonyl addition", ("C#CC", "O=CCCC=O"), "CC#CC(O)CCC=O"),
    ("secondary amine reductive amination", ("O=CCCC=O", "CNC"), "CN(C)CCCC=O"),
    ("reductive amination with ammonia", ("CC(=O)CCC=O", "N"), "CC(N)CCC=O"),
    ("reductive amination", ("CC=O", "NCCC=O"), "CCNCCC=O"),
    ("phenol Williamson synthesis", ("Nc1ccc(O)cc1", "CCBr"), "CCOc1ccc(N)cc1"),
    ("amine alkylation", ("CN", "BrCCCCBr"), "CNCCCCBr"),
])
def test_event_does_not_certify_selective_route(reaction, inputs, target):
    target = Chem.CanonSmiles(target)
    assert any(target in group for group in octk.reaction_outcomes(
        inputs[0], reaction, inputs[1])["outcomes"])
    assert not _step(inputs, reaction, target, "competition")
    assert not _step(inputs[::-1], reaction, target, "competition")


@pytest.mark.parametrize("reaction,inputs,target", [
    ("acetylide carbonyl addition", ("C#CCCC1OCCO1", "C=O"), "OCC#CCCC1OCCO1"),
    ("secondary amine reductive amination", ("COC(=O)CCC=O", "CNC"), "COC(=O)CCCN(C)C"),
    ("amine alkylation", ("CN", "BrCCc1ccc(Br)cc1"), "CNCCc1ccc(Br)cc1"),
])
def test_noncompeting_sites(reaction, inputs, target):
    assert _step(inputs, reaction, Chem.CanonSmiles(target), "control")


def _plan(target, stock, **kwargs):
    limits = dict(stock_only=True, carbon_stock=True, first_match=True, max_steps=3,
                  max_nodes=30, forward_depth=1, show=False)
    return octk.plan_retrosynthesis(target, stock, **(limits | kwargs))


def test_aminophenol_needs_matched_protection():
    args = ("[13CH3]COc1ccc(N)cc1", ["Nc1ccc(O)cc1", "[13CH3]CI"])
    route = _plan(*args, forward_depth=0)
    assert route["steps"].reaction.tolist() == [
        "Boc amine protection", "phenol Williamson synthesis", "Boc deprotection"]
    alternative = _plan(*args, exclude=["Boc deprotection"])
    assert alternative["steps"].reaction.tolist() == [
        "aniline acetylation", "phenol Williamson synthesis", "acetanilide hydrolysis"]
    for opts in (dict(protection=False), dict(max_steps=2)):
        assert not _plan(*args, **opts)["found"]


def test_prepared_ketal_releases_exact_diol():
    args = ("CCCCC(C)N", ["C=CCCC1(C)OC[C@H](C)O1", "N"])
    route = _plan(*args)
    assert route["steps"].reaction.tolist() == [
        "alkene hydrogenation", "vicinal diol-releasing cyclic acetal or ketal deprotection",
        "reductive amination with ammonia"]
    assert route["steps"].iloc[1].coproducts == (Chem.CanonSmiles("OC[C@H](C)O"),)
    for opts in (dict(max_steps=2), dict(forward_depth=0), dict(exclude=["alkene hydrogenation"]),
                 dict(exclude=[route["steps"].iloc[1].reaction])):
        assert not _plan(*args, **opts)["found"]


def test_six_membered_mask_keeps_remote_configuration_and_label():
    target = Chem.CanonSmiles("C[C@H](F)CC=O")
    precursor = Chem.CanonSmiles("C[C@H](F)CC1OC[13CH2]CO1")
    opposite = Chem.CanonSmiles("C[C@@H](F)CC1OC[13CH2]CO1")
    blocks = list(_release_options(target, Chem.MolFromSmiles(target), {opposite, precursor}, ()))
    (step,), = blocks
    assert step["inputs"] == (precursor,)
    assert step["coproducts"] == (Chem.CanonSmiles("OC[13CH2]CO"),)


def test_tertiary_haloamine_can_still_close():
    inputs = ("Oc1ccccc1", "CN(C)CCBr")
    assert not _step(inputs, "phenol Williamson synthesis", "CN(C)CCOc1ccccc1", "competition")
