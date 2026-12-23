"""Phenol capture on activated azines: atom identity, site competition and replay."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


REACTION = "activated chloroazine substitution with a phenol"
PHENOL = "Oc1ccccc1"


def group(ether):
    return tuple(sorted(("Cl", Chem.CanonSmiles(ether))))


def plan(target, feeds, steps=1, depth=0):
    return octk.plan_retrosynthesis(
        target, feeds, max_steps=steps, forward_depth=depth, max_nodes=30,
        first_match=True, stock_only=True, carbon_stock=True, strict_stereo=True, show=False)


@pytest.mark.parametrize("site", [
    "Clc1ccncc1", "Clc1ccccn1", "Clc1ncccn1", "Clc1cnccc1C#N", "Clc1cnc([N+](=O)[O-])cc1",
])
def test_phenolic_oxygen_and_remote_stereo_survive(site):
    donor = "C[C@H](F)c1ccc([18OH])cc1"
    product = "C[C@H](F)c1ccc([18O]" + site[2:].replace("1", "2") + ")cc1"
    report = octk.reaction_outcomes(site, REACTION, donor, explain=True)
    assert report["outcomes"] == [group(product)]
    row, = report["ranked_outcomes"]
    assert Counter(ref for part in row["why"]["changes"]["product_origins"] for ref in part) == Counter(
        (slot, atom.GetIdx()) for slot, feed in enumerate((site, donor))
        for atom in Chem.MolFromSmiles(feed).GetAtoms())


def test_exact_stock_for_the_ether_bridge():
    target = "COc1ccc([18O]c2ccccn2)cc1"
    feeds = ["Clc1ccccn1", "COc1ccc([18OH])cc1"]
    step, = plan(target, feeds)["steps"].itertuples()
    assert step.reaction == REACTION and step.coproducts == ("Cl",)
    assert step.forward_product == Chem.CanonSmiles(target)
    for donor in ("COc1ccc(O)cc1", "C[18O]c1ccc(O)cc1"):
        assert not plan(target, [feeds[0], donor])["found"]


@pytest.mark.parametrize("halide,stem", [("F", "fluoro"), ("Cl", "chloro"), ("Br", "bromo")])
def test_reverse_requires_actual_activated_halide(halide, stem):
    target = "COc1cccc(Oc2ccncc2)c1"
    feed = halide + "c1ccncc1"
    step, = plan(target, [feed, "COc1cccc(O)c1"])["steps"].itertuples()
    assert step.reaction == f"activated {stem}azine substitution with a phenol"
    assert step.coproducts == (halide,) and Chem.CanonSmiles(feed) in step.inputs


def test_distinct_activated_chlorides_are_unranked_alternatives():
    result = octk.reaction_outcomes("Clc1cc(Cl)ncc1", REACTION, PHENOL)
    assert set(result["outcomes"]) == {
        group("c1ccccc1Oc1cc(Cl)ncc1"), group("Clc1cc(Oc2ccccc2)ncc1")}
    assert not result["major_outcomes"]


@pytest.mark.parametrize("feed", [
    "Clc1ccccc1", "Clc1cnccc1", "Clc1cnccc1CC#N", "Clc1cncc(C#N)c1", "Brc1ccccn1",
    "Clc1cc(F)ncc1", "Clc1cc(Br)ncc1", "Clc1cc(O)ncc1", "Clc1cc(CCl)ncc1",
])
def test_inactive_or_competing_electrophile(feed):
    assert not octk.reaction_outcomes(feed, REACTION, PHENOL)["outcomes"]


@pytest.mark.parametrize("donor", [
    "CCO", "Oc1ccccn1", "COc1ccccc1", "Oc1ccccc1.C", "[Na+].[O-]c1ccccc1",
    "Oc1ccc(N)cc1", "Oc1ccc(S)cc1", "Oc1ccc(O)cc1", "Oc1ccc(C(=O)Cl)cc1",
])
def test_other_donors_or_competing_sites(donor):
    assert not octk.reaction_outcomes("Clc1ccccn1", REACTION, donor)["outcomes"]


@pytest.mark.parametrize("depth", [0, 1])
def test_masked_phenol_requires_coupling_before_demethylation(depth):
    target = "Oc1ccc(Oc2ncc(Br)cn2)cc1"
    feeds = ["COc1ccc(O)cc1", "Clc1ncc(Br)cn1"]
    first, last = plan(target, feeds, 2, depth)["steps"].itertuples()
    assert first.reaction == REACTION
    assert first.product == Chem.CanonSmiles("COc1ccc(Oc2ncc(Br)cn2)cc1")
    assert last.reaction == "aryl methyl ether cleavage" and last.inputs == (first.product,)
    assert last.forward_product == Chem.CanonSmiles(target)
    assert Counter(ref[1] for ref in last.route_origins.values()) == {
        Chem.CanonSmiles(feeds[0]): 6, Chem.CanonSmiles(feeds[1]): 4}
