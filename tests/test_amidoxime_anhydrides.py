"""Trace nitrile and anhydride atoms independently of the route search."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _amidoxime_anhydrides as rules


def inventory(*structures):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for s in structures for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def outcomes(feed, reaction, partner):
    return octk.reaction_outcomes(feed, reaction, partner)["outcomes"]


def plan(target, stock, steps, **options):
    return octk.plan_retrosynthesis(
        target, stock, max_steps=steps, max_nodes=30, stock_only=True, first_match=True,
        strict_stereo=True, carbon_stock=True, review_competition=True, show=False, **options)


def test_atom_origins_distinguish_both_nitrogens_and_both_anhydride_arms():
    feed = "[15N]#[13C]c1ccc(C(=O)O)cc1"
    reagent = "[14NH2][18OH]"
    [(intermediate,)] = outcomes(feed, rules._ADDITION, reagent)
    assert intermediate == Chem.CanonSmiles("[15NH]=[13C]([14NH][18OH])c1ccc(C(=O)O)cc1")
    assert inventory(intermediate) == inventory(feed, reagent)
    donor = "C[13C](=[17O])OC(C)=O"
    report = octk.reaction_outcomes(intermediate, rules._CLOSURES[1], donor)
    assert not report["major_outcomes"]
    expected = set()
    for c5, acid, water in (("[13c]", "CC(=O)O", "[17OH2]"), ("c", "C[13C](=[17O])O", "O")):
        ring = f"C{c5}1[15n][13c](-c2ccc(C(=O)O)cc2)[14n][18o]1"
        expected.add(tuple(sorted(map(Chem.CanonSmiles, (ring, acid, water)))))
    assert set(report["outcomes"]) == expected
    for group in expected:
        assert inventory(*group) == inventory(intermediate, donor)


@pytest.mark.parametrize("tail,offset", [("C", 0), ("CC", 2)])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_tautomers_converge_and_replay_without_losing_stereo(tail, offset, tag):
    donor = Chem.CanonSmiles(tail + "C(=O)OC(=O)" + tail)
    side = f"C[C{tag}H](F)"
    target = Chem.CanonSmiles(side + "c1noc(" + tail + ")n1")
    cuts = octk.retrosynthesis(target, return_details=True)
    for index, end in enumerate(("C(N)=NO", "C(=N)NO")):
        feed = Chem.CanonSmiles(side + end)
        reaction = rules._CLOSURES[offset + index]
        [group] = outcomes(feed, reaction, donor)
        assert set(group) == {target, "O", tail + "C(=O)O"}
        assert inventory(*group) == inventory(feed, donor)
        assert any(r["forward_reaction"] == reaction and r["forward_status"] == "exact_match"
                   and set(r["precursors"]) == {feed, donor} for r in cuts)


@pytest.mark.parametrize("feed", [
    "N#Cc1ccccc1C(=O)O", "N#Cc1ccc(C(=O)OC(C)C)cc1", "N#Cc1ccc(C(=O)Cl)cc1",
    "N#Cc1ccc(C(=O)[O-])cc1", "N#Cc1ccc(C(=O)O)c(C#N)c1", "N#Cc1ccc(C(=O)O)c(C=O)c1",
    "N#Cc1ccc(C(=O)O)c(N)c1", "N#CCC(=O)OC", "N#Cc1ccc(C(=O)O)c(O)c1",
])
def test_remote_group_scope(feed):
    for name in rules._OTHER_SITE:
        assert not outcomes(feed, name, "NO")


@pytest.mark.parametrize("reagent", ["NO.O", "NOC", "CNO", "[NH3+]O", "NN"])
def test_free_hydroxylamine_required(reagent):
    for name in rules._OTHER_SITE:
        assert not outcomes("N#Cc1ccc(C(=O)OC)cc1", name, reagent)


@pytest.mark.parametrize("donor", [
    "CC(=O)OC(=O)CC", "CC(=O)O", "CC(=O)OC", "CC(=O)Cl", "CC(=O)OC(C)=O.O", "O=C1CCC(=O)O1",
])
def test_no_mixed_or_implicit_anhydride(donor):
    for name in rules._CLOSURES:
        for feed in ("CCC(N)=NO", "CCC(=N)NO"):
            assert not outcomes(feed, name, donor)


@pytest.mark.parametrize("arm", ["C", "CC"])
def test_ester_capture_and_nitrile_addition_are_separate_first_events(arm):
    ester = arm + "OC(=O)c1ccc(C#N)cc1"
    addition = arm + "OC(=O)c1ccc(C(=N)NO)cc1"
    hydroxamate = "N#Cc1ccc(C(=O)NO)cc1"
    for target, rival in ((addition, (arm + "O", hydroxamate)), (hydroxamate, (addition,))):
        route = plan(target, [ester, "NO"], 1)
        step, = route["steps"].itertuples()
        assert inventory(step.product, *step.coproducts) == inventory(ester, "NO")
        assert step.other_products == (tuple(sorted(rival)),)
        assert step.selectivity == "unranked"
        assert route["competition"].iloc[0].condition_alternatives == step.other_products


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_acid_route_and_ester_route_keep_the_same_carbon_sources(mode):
    acid = Chem.CanonSmiles("N#Cc1ccc(C(=O)O)cc1")
    donor = "CCC(=O)OC(=O)CC"
    feeds = [acid, "NO", donor, "CCO"]
    target = "CCOC(=O)c1ccc(-c2noc(CC)n2)cc1"
    for last in ("esterification", rules._CLOSURES[3]):
        route = plan(target, feeds, 3, search=mode, final_reaction=last)
        first, second, third = route["steps"].itertuples()
        assert third.reaction == last
        assert Counter(x[1] for x in third.route_origins.values()) == {acid: 8, donor: 3, "CCO": 2}
        if last == "esterification":
            assert first.reaction == rules._ADDITION and not first.other_products
            assert second.reaction == rules._CLOSURES[3]
        else:
            assert first.reaction == "esterification" and second.other_products
    assert not plan(target, feeds, 2, search=mode)["found"]


def test_no_assumed_esterification_of_open_hydroxyamidine():
    for group in ("C(N)=NO", "C(=N)NO"):
        core = "OC(=O)c1ccc(" + group + ")cc1"
        assert not plan("C" + core, [core, "CO"], 1, final_reaction="esterification")["found"]


def test_hydroxamate_keeps_nitrile_and_releases_the_original_alkoxy_oxygen():
    ester = "C[18O]C(=O)c1ccc(C#[15N])cc1"
    partner = "[14NH2][17OH]"
    [group] = outcomes(ester, rules._SUBSTITUTION, partner)
    assert set(group) == {"C[18OH]", Chem.CanonSmiles("[15N]#Cc1ccc(C(=O)[14NH][17OH])cc1")}
    assert inventory(*group) == inventory(ester, partner)


def test_reverse_only_requires_the_correct_arm_and_permitted_reaction():
    target = "CCc1noc(C)n1"
    feed = "CCC(N)=NO"
    stocks = [feed, "CC(=O)OC(C)=O"]
    assert plan(target, stocks, 1, forward_depth=0)["found"]
    assert not plan(target, [feed, "CCC(=O)OC(=O)CC"], 1, forward_depth=0)["found"]
    assert not plan(target, stocks, 1, exclude=[rules._CLOSURES[0]])["found"]


@pytest.mark.parametrize("feed", [
    "N=C(NO)c1ccccc1C(=O)O", "N=C(NO)c1ccc(O)cc1", "N=C(NO)c1ccc(N)cc1",
    "N=C(NO)c1ccc(C=O)cc1", "N=C(NO)c1ccc(C#N)cc1",
])
def test_no_unqualified_closure_on_competing_sites(feed):
    assert not outcomes(feed, rules._CLOSURES[1], "CC(=O)OC(C)=O")
