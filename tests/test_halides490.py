"""Exact donor replay, competing sites and the inverse of ketone annulation."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _primary_transfer as azole, _transfer466 as azine
from organic_chemistry_toolkit._advanced_families import _THIO_KETONE, _AZA_AMINE, _AZA_SECONDARY
from organic_chemistry_toolkit._donors481 import _ALPHA
from organic_chemistry_toolkit.route_planner import _step


def products(*xs):
    return tuple(sorted(map(Chem.CanonSmiles, xs)))


def plan(goal, stock, depth, **kwargs):
    return octk.plan_retrosynthesis(
        goal, stock, max_nodes=30, max_steps=depth, forward_depth=1, stock_only=True,
        strict_stereo=True, carbon_stock=True, review_competition=True,
        first_match=True, show=False, **kwargs)


@pytest.mark.parametrize("ring,count", [("c1ccccc1", 1), ("c1cccs1", 1), ("c1cc(F)ccc1", 2)])
def test_reverse_annulation_preserves_atom_roles(ring, count):
    feed = "C[13C](=O)[13CH2][34S]" + ring
    result = octk.reaction_outcomes(feed, _THIO_KETONE)
    assert len(result["outcomes"]) == count and not result["major_outcomes"]
    for target, water in result["outcomes"]:
        assert water == "O"
        assert any(r["forward_reaction"] == _THIO_KETONE and r["forward_status"] == "exact_match"
                   and r["precursors"] == products(feed)
                   for r in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("target", ["c1ccc2sccc2c1", "Cc1cc2ccccc2s1", "Cc1csc(C)c1", "Cc1coc2ccccc12"])
def test_no_unrelated_annulation_cut(target):
    assert not any(r["forward_reaction"] == _THIO_KETONE
                   for r in octk.retrosynthesis(target, return_details=True))


def test_iodoazine_and_fluoroazine_are_distinct_competing_sites():
    feeds = ("Fc1cccc(I)n1", "C[15NH2]")
    step = _step(feeds, azine._AZINES[4], Chem.CanonSmiles("C[15NH]c1cccc(F)n1"), "compare")
    assert step["selectivity"] == "unranked"
    assert step["other_products"] == (products("C[15NH]c1cccc(I)n1", "F"),)
    assert step["coproducts"] == ("I",)


@pytest.mark.parametrize("feed,partner", [
    ("Ic1ccccc1", "CN"), ("Ic1cccnc1", "CCN"), ("Ic1ccncc1", "CC(=O)N"),
    ("Ic1ccncc1", "NCCN"), ("Ic1ccncc1", "CN(C)C"), ("Ic1ccncc1", "OCCN"),
])
def test_iodide_alone_does_not_establish_substitution(feed, partner):
    assert not octk.reaction_outcomes(feed, azine._AZINES[4], partner)["outcomes"]


@pytest.mark.parametrize("name,partner", [(_AZA_AMINE, "CCN"), (_AZA_SECONDARY, "CNC")])
def test_azine_bound_amino_groups_are_not_free_diamines(name, partner):
    assert octk.reaction_outcomes("CNc1nc(Cl)nc(NC)n1", name, partner)["outcomes"]
    for feed in ("NCCNc1nc(Cl)ncc1", "CNc1nc(Cl)nc(CCN)n1", "Clc1nccc(S(=O)(=O)Cl)c1"):
        assert not octk.reaction_outcomes(feed, name, partner)["outcomes"]


@pytest.mark.parametrize("x", ["Cl", "I", "Br"])
def test_carbonyl_compatible_n_capture(x):
    names = azole._RING_SITES[x]
    for donor, ring in (("CC(=O)[13CH2]" + x, "c1cc[nH]n1"), ("C" + x, "O=Cc1cnc[nH]1")):
        groups = {g for name in names for g in octk.reaction_outcomes(donor, name, ring)["outcomes"]}
        assert groups and all(x in g for g in groups)
        for g in groups:
            target, = set(g) - {x}
            assert any(r["forward_reaction"] in names and r["forward_status"] == "exact_match"
                       and tuple(sorted(r["precursors"])) == products(donor, ring)
                       for r in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("donor,ring", [
    ("BrCCC(C)=O", "c1cc[nH]n1"), ("BrCC=O", "c1cc[nH]n1"),
    ("CC(=O)CBr", "O=Cc1cnc[nH]1"), ("CBr", "O=CCc1cnc[nH]1"),
    ("CBr", "CC(=O)c1cnc[nH]1"), ("CBr", "O=Cc1nc(C=O)c[nH]1"),
    ("CBr", "O=Cc1ccoc1-c1cnc[nH]1"), ("CC(=O)CBr", "Nc1ncc[nH]1"),
])
def test_competing_carbonyls_remain_blocked(donor, ring):
    assert not any(octk.reaction_outcomes(donor, name, ring)["outcomes"] for name in azole._RING_SITES["Br"])


def test_both_alpha_sites_and_real_bromine_stock():
    ketone = "CCC(C)=O"
    result = octk.reaction_outcomes(ketone, _ALPHA, "BrBr")
    assert not result["major_outcomes"]
    assert set(result["outcomes"]) == {products(x, "Br") for x in ("CCC(=O)CBr", "CC(=O)C(C)Br")}
    step, = plan("CCC(=O)CBr", [ketone, "BrBr"], 1, final_reaction=_ALPHA)["steps"].itertuples()
    assert step.other_products == (products("CC(=O)C(C)Br", "Br"),)
    assert not plan("CCC(=O)CBr", [ketone], 1, final_reaction=_ALPHA)["found"]


@pytest.mark.parametrize("ketone", ["CC(=O)c1ccccc1", "CC(=O)CC=O", "CC(=O)CCBr", "CC(=O)CO", "CC(=O)CN", "CC(=O)C=C"])
def test_bromination_scope(ketone):
    assert not octk.reaction_outcomes(ketone, _ALPHA, "BrBr")["outcomes"]


def test_prepare_thioether_close_ring_and_use_supplied_iodide():
    stock = ["Sc1ccc(O)cc1", "CC(=O)CBr", "CCCI"]
    steps = plan("Cc1csc2ccc(OCCC)cc12", stock, 3)["steps"]
    assert _THIO_KETONE in set(steps.reaction)
    assert Counter(ref[1] for ref in steps.iloc[-1].route_origins.values()) == {
        Chem.CanonSmiles(s): n for s, n in zip(stock, (6, 3, 3))}
