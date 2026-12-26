"""Explicit one-carbon sources, site alternatives and local stereo."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aldoxime_ethers as oxime
from organic_chemistry_toolkit import _epoxide_transfer as ep
from organic_chemistry_toolkit import _formyl_transfer as formyl


def plan(target, stock, **kwargs):
    return octk.plan_retrosynthesis(
        target, stock, max_steps=4, max_nodes=30, forward_depth=1, first_match=True,
        stock_only=True, carbon_stock=True, review_competition=True, show=False, **kwargs)


def products(*args, **kwargs):
    report = octk.reaction_outcomes(*args, **kwargs)
    assert not report["major_outcomes"] and not report["invalid_outcomes"]
    return set(report.get("product_outcomes", report["outcomes"]))


@pytest.mark.parametrize("module", [formyl, ep])
def test_exact_reverse_and_coproducts(module):
    for name, _, _, _, inputs, expected in module._families():
        assert products(inputs[0], name, inputs[1]) == {tuple(sorted(map(Chem.CanonSmiles, expected)))}
        assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
                   and sorted(cut["precursors"]) == sorted(map(Chem.CanonSmiles, inputs))
                   for cut in octk.retrosynthesis(expected[0], return_details=True))


def test_both_ortho_sites_and_labeled_formyl_carbon():
    assert products("OCc1cc(C)ccc1", formyl._STEPS[0], "CN(C)[13CH]=O") == {
        ("CNC", Chem.CanonSmiles("OCc1c([13CH]=O)c(C)ccc1")),
        ("CNC", Chem.CanonSmiles("OCc1cc(C)ccc1[13CH]=O")),
    }


@pytest.mark.parametrize("feed", [
    "OCc1c(C)cccc1C", "COCc1ccccc1", "OCCc1ccccc1", "OCc1ccc(Br)cc1",
    "OCc1ccc(C#N)cc1", "OCc1ccc(CO)cc1", "OCc1ccc(C=O)cc1",
])
def test_no_generic_arene_formylation(feed):
    assert not products(feed, formyl._STEPS[0], "CN(C)C=O")


@pytest.mark.parametrize("feed", ["c1cnc[nH]1", "Cn1c(C)ncc1", "Cn1cccc1", "Cn1cnc2[nH]c(=O)n(C)c(=O)c21"])
def test_require_unoccupied_c2_and_no_free_nh(feed):
    assert not products(feed, formyl._STEPS[2], "CN(C)C=O")


@pytest.mark.parametrize("index,donor,arm", [(0, "CN(C)C=O", "CON"), (1, "O=CN1CCCCC1", "CCON")])
@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_retain_actual_arm_and_formyl_carbon(index, donor, arm, mode):
    result = plan("NCc1ccccc1CO", ["OCc1ccccc1", donor, arm], search=mode)
    first, second, third = result["steps"].itertuples()
    assert (first.reaction, second.reaction, third.reaction) == (
        formyl._STEPS[index], oxime._CAPTURE[index], oxime._REDUCE[index])
    assert third.coproducts == (arm[:-1],)
    assert Counter(v[1] for v in third.route_origins.values()) == {"OCc1ccccc1": 7, donor: 1}
    assert not products("OCc1ccccc1", formyl._STEPS[1 - index], donor)


@pytest.mark.parametrize("index,donor,leaving", [
    (0, "[13CH2-][S+](C)C", "CSC"), (1, "[13CH2-][S+](C)(C)=O", "CS(C)=O"),
])
def test_ylide_carbon_and_carbonyl_oxygen(index, donor, leaving):
    assert products("CC=[18O]", ep._YLIDES[index], donor) == {("CC1[13CH2][18O]1", leaving)}
    assert not products("CC=[18O]", ep._YLIDES[1 - index], donor)


@pytest.mark.parametrize("substrate", ["CC(=O)O", "CC(=O)OC", "CC(=O)CC=O", "C=CC=O", "OCCC=O"])
def test_ylide_scope(substrate):
    assert not products(substrate, ep._YLIDES[0], "[CH2-][S+](C)C")


def test_faces_do_not_assign_remote_center_or_add_a_third_product():
    for remote in ("CC(F)", "C[C@H](F)", "C[C@@H](F)"):
        groups = products(remote + "C=O", ep._YLIDES[0], "[CH2-][S+](C)C", enumerate_faces=True)
        assert groups == {tuple(sorted(("CSC", Chem.CanonSmiles(remote + tag + "1CO1"))))
                          for tag in ("[C@H]", "[C@@H]")}
    assert products("CC(C)=O", ep._YLIDES[0], "[CH2-][S+](C)C", enumerate_faces=True) == {
        ("CC1(C)CO1", "CSC")}


@pytest.mark.parametrize("tag", ["[C@H]", "[C@@H]"])
def test_opening_keeps_same_oxygen_and_neighbor_order(tag):
    # Neighbors at the unbroken center: methyl, oxygen, methylene, H.
    feed = Chem.MolFromSmiles("C" + tag + "1C[18O]1")
    target = Chem.CanonSmiles("C" + tag + "([18OH])Cn1ccc(C)n1")
    for root in range(feed.GetNumAtoms()):
        drawn = Chem.MolToSmiles(feed, rootedAtAtom=root, canonical=False)
        assert products(drawn, ep._OPEN[0], "Cc1cc[nH]n1") == {(target,)}


def test_azole_orientations_and_unsupported_epoxides():
    step, = plan("CC(O)Cn1ccc(C)n1", ["CC1CO1", "Cc1cc[nH]n1"])["steps"].itertuples()
    assert step.other_products == ((Chem.CanonSmiles("CC(O)Cn1nccc1C"),),)
    for substrate in ("COC1CO1", "CC1OC1C", "OCC1CO1"):
        assert not products(substrate, ep._OPEN[0], "Cc1cc[nH]n1")


@pytest.mark.parametrize("ylide", ["[CH2-][S+](C)C", "[CH2-][S+](C)(C)=O"])
def test_split_carbon_inventory_and_missing_methylene(ylide):
    target = "CCC(OC)(Cn1cncn1)c1ccccc1"
    feeds = ["CCC(=O)c1ccccc1", "c1nc[nH]n1", "CI", "C1CCOC1"]
    assert not plan(target, feeds)["found"]
    steps = plan(target, [*feeds, ylide])["steps"]
    assert len(steps) == 3
    assert Counter(v[1] for v in steps.iloc[-1]["route_origins"].values()) == {
        feeds[0]: 9, feeds[1]: 2, feeds[2]: 1, ylide: 1}
