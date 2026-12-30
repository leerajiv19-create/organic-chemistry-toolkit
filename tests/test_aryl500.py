"""Check conditional N-arylations, competing sites and exact stock order."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aromatic469, _aryl500


def plan(goal, feeds, **options):
    defaults = dict(stock_only=True, carbon_stock=True, strict_stereo=True, max_steps=1,
                    max_nodes=30, forward_depth=0, first_match=True, review_competition=True,
                    show=False)
    return octk.plan_retrosynthesis(goal, feeds, **(defaults | options))


@pytest.mark.parametrize("atom,mass,name", [
    ("Br", 81, _aryl500._PRIMARY), ("I", 127, _aryl500._IODIDE)])
@pytest.mark.parametrize("hand", ["@", "@@"])
def test_stock_halogen_and_remote_configuration(atom, mass, name, hand):
    aryl = f"[{mass}{atom}]c1ccc(Cl)cc1"
    amine = f"CC[C{hand}H](C)[15NH2]"
    goal = f"CC[C{hand}H](C)[15NH]c1ccc(Cl)cc1"
    step, = plan(goal, [aryl, amine])["steps"].itertuples()
    assert step.reaction == name and step.check == "exact_match"
    assert step.inputs == tuple(map(Chem.CanonSmiles, (aryl, amine)))
    assert step.coproducts == (f"[{mass}{atom}H]",)
    assert Counter(ref[1] for ref in step.route_origins.values()) == {
        Chem.CanonSmiles(aryl): 6, Chem.CanonSmiles(amine): 4}
    other = amine.replace(hand, "@@" if hand == "@" else "@")
    assert not plan(goal, [aryl, other])["found"]


@pytest.mark.parametrize("name,donor,fragment", [
    (_aryl500._PRIMARY, "CCN", "NCC"), (_aromatic469._LACTAM, "O=C1CCCN1", "N2CCCC2=O")])
def test_distinct_sites_are_alternatives_not_coproducts(name, donor, fragment):
    aryl = "Cc1ccc(Br)cc1Br"
    goals = {Chem.CanonSmiles(s) for s in (
        f"Cc1ccc({fragment})cc1Br", f"Cc1ccc(Br)cc1{fragment}")}
    report = octk.reaction_outcomes(aryl, name, donor, explain=True)
    assert not report["major_outcomes"] and not report["invalid_outcomes"]
    assert set(report["outcomes"]) == {tuple(sorted(("Br", g))) for g in goals}
    for g in goals:
        step, = plan(g, [aryl, donor])["steps"].itertuples()
        assert step.coproducts == ("Br",) and step.selectivity == "unranked"
        assert set(step.other_products) == set(report["outcomes"]) - {tuple(sorted(("Br", g)))}
    symmetric = octk.reaction_outcomes("Brc1ccc(Br)cc1", name, donor)
    assert len(symmetric["outcomes"]) == 1 and not symmetric["major_outcomes"]


@pytest.mark.parametrize("aryl", [
    "Brc1ccncc1", "Clc1ccccc1", "BrCc1ccccc1", "Ic1ccc(Br)cc1",
    "Brc1ccc(N)cc1", "Brc1ccc(C=O)cc1", "Brc1ccc(CBr)cc1",
    "Brc1ccc(B(O)O)cc1", "Brc1ccc(C(=O)Cl)cc1", "Brc1cc(Br)cc(Br)c1",
    "Brc1cc(F)ccc1C#N", "Brc1ccccc1.CC"])
def test_wrong_or_competing_electrophile(aryl):
    assert not octk.reaction_outcomes(aryl, _aryl500._PRIMARY, "CCN")["outcomes"]


@pytest.mark.parametrize("donor", [
    "NC(=O)C", "CNC", "Nc1ccccc1", "NCCN", "NCCO", "NCCS", "NCC(=O)O",
    "NCCc1ccc(Br)cc1", "[NH3+]CC", "NCCN(C)C(=O)Cl", "NCC.[Cl-]"])
def test_wrong_or_competing_donor(donor):
    assert not octk.reaction_outcomes("Brc1ccccc1", _aryl500._PRIMARY, donor)["outcomes"]


@pytest.mark.parametrize("donor", ["O=C1CC(O)CN1", "O=C1CCC(CO)N1", "O=C1CC(c2ccc(O)cc2)CN1",
                                   "O=C1CC(c2ccc(Br)cc2)CN1", "O=C1CC(N)CN1"])
def test_lactam_competitors(donor):
    assert not octk.reaction_outcomes("Brc1ccccc1", _aromatic469._LACTAM, donor)["outcomes"]


def test_tertiary_alcohol_on_lactam():
    feed = "O=C1CC(C(C)(C)O)CN1"
    target = "O=C1CC(C(C)(C)O)CN1c1ccccc1"
    step, = plan(target, [feed, "Brc1ccccc1"])["steps"].itertuples()
    assert step.reaction == _aromatic469._LACTAM and step.product == Chem.CanonSmiles(target)


@pytest.mark.parametrize("donor,fragment", [("CCN", "NCC"), ("O=C1CCCN1", "N2CCCC2=O")])
def test_early_bromination_and_displacement_before_coupling(donor, fragment):
    feeds = ["Cc1ccc(Br)cc1", "O=C1CCC(=O)N1Br", "CCC(=O)O", donor]
    goal = f"CCC(=O)OCc1ccc({fragment})cc1"
    result = plan(goal, feeds, max_steps=3, forward_depth=1)
    brominate, ester, join = result["steps"].itertuples()
    assert brominate.inputs == tuple(feeds[:2])
    assert ester.inputs == (feeds[2], brominate.product)
    assert join.inputs == (ester.product, donor)
    assert join.product == Chem.CanonSmiles(goal)
    assert ester.coproducts == join.coproducts == ("Br",)
    assert not plan(goal, feeds, max_steps=2, forward_depth=1)["found"]
    assert not plan(goal, feeds, max_steps=3, forward_depth=1, exclude=[join.reaction])["found"]
