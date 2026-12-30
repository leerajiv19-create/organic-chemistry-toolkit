"""Competing Boc sites, acyl versus alkyl bromides and malonic acid replay."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _amines494 as a, _acyl_transfer452 as b, _snar469 as s
from organic_chemistry_toolkit.route_planner import _step

LOSS = "malonic acid derivative decarboxylation"
BOC = "CC(C)(C)OC(=O)"


def group(*items):
    return tuple(sorted(map(Chem.CanonSmiles, items)))


def plan(target, stock, **kw):
    settings = dict(stock_only=True, carbon_stock=True, first_match=True, review_competition=True,
                    strict_stereo=True, max_nodes=30, max_steps=1, forward_depth=0, show=False)
    return octk.plan_retrosynthesis(target, stock, **(settings | kw))


def atoms(smiles):
    return Counter((atom.GetAtomicNum(), atom.GetIsotope(), atom.GetFormalCharge())
                   for x in smiles for atom in Chem.AddHs(Chem.MolFromSmiles(x)).GetAtoms())


@pytest.mark.parametrize("name,feeds", [
    (a._MIXED, ("[15NH2]CCc1ccc([18OH])cc1", "CC(C)(C)O[13C](=O)[17O]C(=O)OC(C)(C)C")),
    (a._LACTAM, ("O=C1CCC[15NH]1", a._DONOR)),
    (b._PRIMARY, ("O=C([81Br])C[79Br]", "Nc1ccccc1C(=O)O")),
    (b._SECONDARY, ("O=C(Br)CBr", "CNCCNC(=O)OC(C)(C)C")),
    (s._ARYL[1], ("CN(C)S(=O)(=O)c1ccc(F)cc1", "CNC")),
    (LOSS, ("C[C@H](F)[13CH]([13C](=O)O)C(=O)O",)),
])
def test_full_accounting(name, feeds):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert report["outcomes"] and not report["major_outcomes"]
    for row in report["ranked_outcomes"]:
        assert atoms(feeds) == atoms(row["products"])
        assert Counter(ref for g in row["why"]["changes"]["product_origins"] for ref in g) == Counter(
            (i, j) for i, x in enumerate(feeds) for j in range(Chem.MolFromSmiles(x).GetNumAtoms()))


@pytest.mark.parametrize("site,bound", [("[18OH]", "[18O]"), ("[15NH2]", "[15NH]")])
def test_both_boc_sites_replay_without_preference(site, bound):
    feed = "N[C@@H](C)Cc1ccc(" + site + ")cc1"
    targets = (BOC + feed, "N[C@@H](C)Cc1ccc(" + bound + "C(=O)OC(C)(C)C)cc1")
    for goal, rival in zip(targets, reversed(targets)):
        step, = plan(goal, [feed, a._DONOR])["steps"].itertuples()
        assert step.reaction == a._MIXED and step.selectivity == "unranked"
        assert step.other_products == (group(rival, "CC(C)(C)O", "O=C=O"),)
        assert Counter(x[1] for x in step.route_origins.values()) == {
            Chem.CanonSmiles(feed): 9, Chem.CanonSmiles(a._DONOR): 5}
        assert not plan(goal, [feed], final_reaction=a._MIXED)["found"]


def test_labelled_boc_arms_and_competing_sites():
    donor = "CC(C)(C)O[13C](=O)[17O]C(=O)OC(C)(C)C"
    groups = octk.reaction_outcomes("NCCc1ccc(O)cc1", a._MIXED, donor)["outcomes"]
    assert len(groups) == 4
    assert sum("O=[13C]=[17O]" in g for g in groups) == 2
    assert sum("O=C=[17O]" in g for g in groups) == 2


@pytest.mark.parametrize("feed", ["NCCN", "NC(N)c1ccccc1", "Oc1ccc(N)cc1", "NCCO",
                                  "NCCc1cc(O)cc(O)c1", "CNCc1ccc(O)cc1", "NCCc1ccc(S)cc1",
                                  "NCCc1cc(N)ccc1CBr", "NCCc1ccc(O)cc1C=O"])
def test_mixed_scope(feed):
    assert not octk.reaction_outcomes(feed, a._MIXED, a._DONOR)["outcomes"]


@pytest.mark.parametrize("feed", ["O=C1CCCN1", "O=C1COC[C@H](C)N1", "O=C1CCCCCN1"])
def test_lactam_round_trip(feed):
    goal = feed + "C(=O)OC(C)(C)C"
    step, = plan(goal, [feed, a._DONOR])["steps"].itertuples()
    assert step.reaction == a._LACTAM and step.coproducts == group("O=C=O", "CC(C)(C)O")
    assert not plan(goal, [feed, a._DONOR], protection=False)["found"]


@pytest.mark.parametrize("feed", ["O=C1CCN1", "O=C1CCCN1C", "O=C1OCCN1",
                                  "O=C1CCC(=O)N1", "O=C1CC(N)CN1", "CC(=O)NC"])
def test_lactam_boundaries(feed):
    assert not octk.reaction_outcomes(feed, a._LACTAM, a._DONOR)["outcomes"]


def test_bromide_identity_and_order():
    report = octk.reaction_outcomes("O=C([81Br])C[79Br]", b._PRIMARY, "Nc1ccccc1C(=O)O")
    assert report["outcomes"] == [group("[81BrH]", "O=C(C[79Br])Nc1ccccc1C(=O)O")]
    for donor in ("BrCCC(=O)Br", "BrCC(=O)Cl", "O=C(Br)C(Br)Br"):
        assert not octk.reaction_outcomes(donor, b._PRIMARY, "CN")["outcomes"]


def test_avoid_beta_branched_substitution_with_protected_nitrogen():
    assert not _step(("CN", "BrCC(C)(CC)NC(=O)OC(C)(C)C"), "amine alkylation",
                     Chem.CanonSmiles("CNCC(C)(CC)NC(=O)OC(C)(C)C"), "check")
    assert _step(("CN", "BrCC(C)NC(=O)OC(C)(C)C"), "amine alkylation",
                 Chem.CanonSmiles("CNCC(C)NC(=O)OC(C)(C)C"), "check")


@pytest.mark.parametrize("ring", ["c1ccccc1F", "c1ccc(F)cc1"])
def test_sulfonamide_activation(ring):
    donor = "CCN(C)S(=O)(=O)" + ring
    assert octk.reaction_outcomes(donor, s._ARYL[1], "C1CCNC1")["outcomes"] == [
        group(donor.replace("F", "N2CCCC2"), "F")]
    assert not octk.reaction_outcomes("CCN(C)S(=O)(=O)c1cccc(F)c1", s._ARYL[1], "CNC")["outcomes"]


def test_loss_of_either_carboxyl_and_no_invented_face():
    feed = "C[C@H](F)[13CH]([13C](=O)O)C(=O)O"
    assert set(octk.reaction_outcomes(feed, LOSS)["outcomes"]) == {
        group("C[C@H](F)[13CH2]C(=O)O", "O=[13C]=O"),
        group("C[C@H](F)[13CH2][13C](=O)O", "O=C=O")}
    diacid = "CCC(C)(C(=O)O)C(=O)O"
    assert not octk.reaction_outcomes(diacid, "beta-keto acid decarboxylation")["outcomes"]
    assert not plan("CC[C@H](C)C(=O)O", [diacid])["found"]
    step, = plan("CCC(C)C(=O)O", [diacid])["steps"].itertuples()
    assert step.reaction == LOSS and step.coproducts == ("O=C=O",)


def test_acid_chloride_can_be_requested_or_prepared_in_suggestion_mode():
    name = "alcohol acylation with acid chloride"
    target = "CCCOC(=O)c1ccccc1"
    donor = "O=C(Cl)c1ccccc1"
    options = dict(stock_only=False, carbon_stock=False, first_match=False, top=1)
    requested = plan(target, ["CCCO"], final_reaction=name, **options)
    assert requested["routes"].iloc[0].missing == (donor,)
    prepared = plan(target, ["CCCO", "O=C(O)c1ccccc1", "O=S(Cl)Cl"], max_steps=2,
                    exclude=["esterification", "alcohol benzoylation"], forward_depth=1, **options)
    first, last = prepared["steps"].itertuples()
    assert first.product == donor and last.reaction == name
