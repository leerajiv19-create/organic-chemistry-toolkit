"""Exact masked intermediates, discarded fragments and competing alkylation sites."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _carbamate487 as carb, _oxadiazolone487 as ox
from organic_chemistry_toolkit.route_planner import _step


def plan(goal, stock, depth, **kw):
    return octk.plan_retrosynthesis(goal, stock, stock_only=True, carbon_stock=True,
        strict_stereo=True, review_competition=True, max_steps=depth, forward_depth=1,
        max_nodes=30, first_match=True, show=False, **kw)


@pytest.mark.parametrize("name,forward,reverse,note,feeds,products", [*ox._families(), *carb._families()])
def test_cuts_and_atom_recovery(name, forward, reverse, note, feeds, products):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    row, = report["ranked_outcomes"]
    assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, products))
    origins = row["why"]["changes"]["product_origins"]
    assert Counter(ref for group in origins for ref in group if ref is not None) == Counter(
        (slot, i) for slot, feed in enumerate(feeds) for i in range(Chem.MolFromSmiles(feed).GetNumAtoms()))
    assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
               and Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(products[0], return_details=True))


def test_three_alkylation_sites_from_same_stock():
    ring = "O=c1[nH]nc(-c2ccc(O)cc2)o1"
    halide = "[13CH3]I"
    groups = [("[13CH3]n1nc(-c2ccc(O)cc2)oc1=O", "I"),
              ("[13CH3]Oc1nnc(-c2ccc(O)cc2)o1", "I"),
              ("[13CH3]Oc1ccc(-c2n[nH]c(=O)o2)cc1",)]
    groups = [tuple(sorted(map(Chem.CanonSmiles, g))) for g in groups]
    for name, group in zip((*ox._SITES["I"], "phenol Williamson synthesis"), groups):
        step = _step((halide, ring), name, max(group, key=len), "test")
        assert step["selectivity"] == "unranked"
        assert set(step["other_products"]) == set(groups) - {group}


def test_carbonyl_source_is_not_interchangeable():
    feeds = ["CCC(=O)NN", "O=[13C](n1ccnc1)n1ccnc1", "CCBr"]
    target = "CCn1nc(CC)o[13c]1=O"
    first, second = plan(target, feeds, 2)["steps"].itertuples()
    assert (first.reaction, second.reaction) == (ox._CLOSE, ox._SITES["Br"][0])
    assert len(first.coproducts) == 2 and len(second.other_products) == 1
    assert not plan(target, [feeds[0], feeds[1].replace("[13C]", "C"), feeds[2]], 2)["found"]


@pytest.mark.parametrize("bad", ["CC(C)I", "CC(C)(C)CI", "ICCI", "COI", "CCI.O"])
def test_invalid_halide(bad):
    for name in ox._SITES["I"]:
        assert not octk.reaction_outcomes(bad, name, "Cc1n[nH]c(=O)o1")["outcomes"]


@pytest.mark.parametrize("amine", ["CN1CC1", "CN1CCC1", "CCN1CCCCC1", "CN(C)C", "CN1CCC(O)CC1"])
def test_outside_demethylation_scope(amine):
    assert not octk.reaction_outcomes(amine, carb._MASK, "O=C(Cl)Oc1ccccc1")["outcomes"]


def test_mask_before_etherification():
    feeds = ["CC(=O)Oc1ccc(C2CCN(C)CC2)cc1", "O=C(Cl)Oc1ccccc1", "CCI"]
    goal = "CCOc1ccc(C2CCNCC2)cc1"
    result = plan(goal, feeds, 4)
    assert result["steps"].reaction.tolist() == [
        carb._MASK, "ester hydrolysis", "phenol Williamson synthesis", carb._FREE]
    assert not plan(goal, feeds, 3, final_reaction=carb._FREE)["found"]
    assert not plan(goal, feeds[:1] + feeds[2:], 4, final_reaction=carb._FREE)["found"]


def test_alkene_is_reduced_before_azole_release():
    feeds = ["Ic1ccc2c(cnn2C2CCCCO2)c1", "C=Cc1ccc(F)cc1"]
    goal = "Fc1ccc(CCc2ccc3[nH]ncc3c2)cc1"
    result = plan(goal, feeds, 3, final_reaction="azole N-THP deprotection")
    assert result["steps"].reaction.tolist() == [
        "Heck coupling", "alkene hydrogenation", "azole N-THP deprotection"]
    assert not plan(goal, feeds, 2, final_reaction="azole N-THP deprotection")["found"]
