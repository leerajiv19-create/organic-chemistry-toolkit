"""Track nitrile atoms through formation, capture and fragment loss."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _nitrile493 as n


def group(*items):
    return tuple(sorted(map(Chem.CanonSmiles, items)))


def plan(goal, stock, **kw):
    settings = dict(carbon_stock=True, stock_only=True, max_nodes=30, max_steps=2,
                    first_match=True, strict_stereo=True, review_competition=True,
                    forward_depth=1, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(settings | kw))


def atoms(xs):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for x in xs
                   for a in Chem.AddHs(Chem.MolFromSmiles(x)).GetAtoms())


@pytest.mark.parametrize("name,feeds,products", [(r[0], r[4], r[5]) for r in n._families()])
def test_balanced_forward_and_literal_reverse(name, feeds, products):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert report["outcomes"] == [group(*products)] and not report["major_outcomes"]
    row, = report["ranked_outcomes"]
    assert atoms(feeds) == atoms(row["products"])
    assert sum(Chem.GetFormalCharge(Chem.MolFromSmiles(x)) for x in feeds) == sum(
        Chem.GetFormalCharge(Chem.MolFromSmiles(x)) for x in row["products"])
    assert Counter(ref for g in row["why"]["changes"]["product_origins"] for ref in g) == Counter(
        (i, j) for i, x in enumerate(feeds) for j in range(Chem.MolFromSmiles(x).GetNumAtoms()))
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and group(*c["precursors"]) == group(*feeds)
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("name,source,residue", [
    (n._HCN, "[13CH]#[15N]", "Cl"), (n._ION, "[13C-]#[15N]", "[Cl-]")])
def test_two_activated_sites_no_preference(name, source, residue):
    feed = "Clc1cc(Cl)ccn1"
    goal = "[15N]#[13C]c1cc(Cl)ccn1"
    other = "[15N]#[13C]c1ccnc(Cl)c1"
    step, = plan(goal, [feed, source], max_steps=1, final_reaction=name)["steps"].itertuples()
    assert step.selectivity == "unranked" and step.coproducts == (residue,)
    assert step.other_products == (group(other, residue),)
    assert Counter(x[1] for x in step.route_origins.values()) == {
        Chem.CanonSmiles(source): 1, Chem.CanonSmiles(feed): 5}


@pytest.mark.parametrize("feed", ["Clc1ccccc1", "Clc1cccnc1", "Clc1ccc(-c2ccncc2)cc1",
                                  "Clc1cc(F)ccn1", "Clc1cc(CBr)ccn1", "Clc1cc(C=O)ccn1",
                                  "Clc1cc(NN)ccn1", "Clc1cc(S)ccn1"])
def test_not_a_generic_halide_exchange(feed):
    assert not octk.reaction_outcomes(feed, n._HCN, "C#N")["outcomes"]
    assert not octk.reaction_outcomes(feed, n._ION, "[C-]#N")["outcomes"]


def test_thioamide_keeps_nitrile_nitrogen():
    report = octk.reaction_outcomes("C[C@H](F)[13C]#[15N]", n._THIO, "[34SH2]")
    assert report["outcomes"] == [group("C[C@H](F)[13C]([15NH2])=[34S]")]


def test_cysteamine_supplies_ring_nitrogen_not_ammonia():
    feed = "CCC#[15N]"
    donor = "[14NH2]CC[34SH]"
    goal = "CCC1=[14N]CC[34S]1"
    step, = plan(goal, [feed, donor], forward_depth=0, max_steps=1)["steps"].itertuples()
    assert step.inputs == tuple(map(Chem.CanonSmiles, (feed, donor)))
    assert step.coproducts == ("[15NH3]",)
    assert Counter(x[1] for x in step.route_origins.values()) == {
        Chem.CanonSmiles(feed): 3, Chem.CanonSmiles(donor): 2}


@pytest.mark.parametrize("feed", ["C#N", "NC#N", "N#CCC#N", "C=CC#N", "CC(=O)C#N",
                                  "ClCC#N", "Clc1nccc(C#N)c1", "O=CCc1ccccc1C#N"])
def test_competing_electrophiles_and_wrong_nitrile(feed):
    for name, donor in ((n._THIO, "S"), (n._RING, "NCCS")):
        assert not octk.reaction_outcomes(feed, name, donor)["outcomes"]


@pytest.mark.parametrize("name,other", [(n._THIO, "CS"), (n._THIO, "[S]"), (n._THIO, "[SH-]"),
                                        (n._RING, "NCCO"), (n._RING, "NCCCS"), (n._RING, "CNCCS")])
def test_wrong_sulfur_source(name, other):
    assert not octk.reaction_outcomes("CCC#N", name, other)["outcomes"]


def test_formation_then_capture_requires_both_feeds():
    stock = ["Clc1ccncc1", "C#N", "S"]
    target = "NC(=S)c1ccncc1"
    first, last = plan(target, stock)["steps"].itertuples()
    assert first.reaction == n._HCN and last.reaction == n._THIO
    assert first.product in last.inputs and ("starting material", "C#N", 0) in last.route_origins.values()
    for missing in range(3):
        assert not plan(target, stock[:missing] + stock[missing+1:])["found"]


@pytest.mark.parametrize("local", ["@", "@@"])
def test_decarboxylation_erases_only_local_stereo(local):
    feed = f"C[C@H](F)[C{local}H](C#N)[13C](=O)[18OH]"
    result = octk.reaction_outcomes(feed, n._DECARB)
    assert result["outcomes"] == [group("C[C@H](F)CC#N", "O=[13C]=[18O]")]
    ester = f"C[C@H](F)[C{local}H](C#N)C(=O)OC"
    assert not octk.reaction_outcomes(ester, n._DECARB)["outcomes"]
    first, last = plan("C[C@H](F)CC#N", [ester])["steps"].itertuples()
    assert first.reaction == "ester hydrolysis" and first.product == last.inputs[0]
    assert last.reaction == n._DECARB and last.coproducts == ("O=C=O",)
    assert not plan("C[C@@H](F)CC#N", [ester])["found"]


def test_avoid_thioamide_sulfonylation_competition():
    assert not octk.reaction_outcomes("CS(=O)(=O)Cl", "sulfonamide formation with a secondary amine",
                                      "CNCCC(N)=S")["outcomes"]
