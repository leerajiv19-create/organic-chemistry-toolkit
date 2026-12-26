"""Allyl reversal, local configuration and inventory-derived phenolic esters."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._allyl_phenols import _CLAISEN, _CLOSURE
from organic_chemistry_toolkit._retained_esters import _phenolic_acyl_handles, _precursors
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("ether,phenol,ring", [
    ("[13CH2]=CCOc1ccccc1", "C=C[13CH2]c1ccccc1O", "CC1[13CH2]c2ccccc2O1"),
    ("C=C[13CH2][18O]c1ccccc1", "[13CH2]=CCc1ccccc1[18OH]", "[13CH3]C1Cc2ccccc2[18O]1"),
    ("C=[13CH]COc1ccccc1", "C=[13CH]Cc1ccccc1O", "C[13CH]1Cc2ccccc2O1"),
])
def test_allyl_ends_reverse_and_the_same_oxygen_closes(ether, phenol, ring):
    for name, start, end in ((_CLAISEN, ether, phenol), (_CLOSURE, phenol, ring)):
        assert octk.reaction_outcomes(start, name)["outcomes"] == [(Chem.CanonSmiles(end),)]
        assert any(r["forward_reaction"] == name and r["precursors"] == (Chem.CanonSmiles(start),)
                   and r["forward_status"] == "exact_match"
                   for r in octk.retrosynthesis(end, return_details=True))


@pytest.mark.parametrize("feed,count", [
    ("C=CCOc1ccccc1", 1), ("C=CCOc1ccc(F)cc1", 1), ("C=CCOc1c(F)cccc1", 1),
    ("C=CCOc1cc(F)ccc1", 2), ("C=CCOc1c(F)cccc1Cl", 0), ("C=CCOC=C", 0),
    ("CC=CCOc1ccccc1", 0), ("C=CC(C)Oc1ccccc1", 0), ("C=CCOc1ccc(OCC=C)cc1", 0),
])
def test_distinct_open_ortho_sites_only(feed, count):
    report = octk.reaction_outcomes(feed, _CLAISEN)
    assert len(set(report["outcomes"])) == count and not report["major_outcomes"]
    mol = Chem.MolFromSmiles(feed)
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    assert set(octk.reaction_outcomes(reverse, _CLAISEN)["outcomes"]) == set(report["outcomes"])


@pytest.mark.parametrize("feed", [
    "C=CCc1cccc(O)c1", "C=CCc1ccc(O)cc1", "C=CCc1ccccc1OC", "C=CCCc1ccccc1O",
    "CC=CCc1ccccc1O", "C=CCc1cc(O)ccc1O", "C=CCc1cc(C=O)ccc1O", "C=CCc1ccccc1[O-]",
])
def test_no_closure_at_wrong_tether_or_competing_site(feed):
    assert not octk.reaction_outcomes(feed, _CLOSURE)["outcomes"]


@pytest.mark.parametrize("side", ["C", "C[C@H](F)C", "C[C@@H](F)C", "CC(F)C"])
def test_face_enumeration_changes_only_c2(side):
    start = f"C=CCc1cc({side})ccc1O"
    report = octk.reaction_outcomes(start, _CLOSURE, enumerate_faces=True)
    expected = {(Chem.CanonSmiles(f"C[C{tag}H]1Cc2cc({side})ccc2O1"),) for tag in ("@", "@@")}
    assert set(report["product_outcomes"]) == expected
    assert not report["major_outcomes"]
    witness = (Chem.CanonSmiles(f"CC1Cc2cc({side})ccc2O1"),)
    assert set(report["outcomes"]) == expected | {witness}
    assert octk.reaction_outcomes(start, _CLOSURE)["outcomes"] == [witness]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_unselective_closure_cannot_claim_one_enantiomer(tag):
    route = octk.plan_retrosynthesis(f"C[C{tag}H]1Cc2ccccc2O1", ["C=CCc1ccccc1O"],
                                     max_steps=1, strict_stereo=True, stock_only=True, show=False)
    assert not route["found"]


@pytest.mark.parametrize("arm", ["CC", "[13CH3]", "C[C@H](F)", "C[C@@H](F)", "c1ccccc1"])
def test_phenol_supplies_the_oxygen_and_acyl_arm_is_exact(arm):
    handles = _phenolic_acyl_handles([arm + "C(=O)Oc1ccccc1"])
    goal = Chem.MolFromSmiles("Cc1ccc([18OH])cc1")
    assert list(_precursors(goal, (), (), handles)) == [
        ("ester hydrolysis", Chem.CanonSmiles(arm + "C(=O)[18O]c1ccc(C)cc1"))]
    assert not list(_precursors(goal, (), {"ester hydrolysis"}, handles))


def test_no_phenolic_acyl_handle_from_other_derivatives():
    assert not _phenolic_acyl_handles([
        "COC(=O)c1ccccc1", "O=C1Oc2ccccc2C1", "NC(=O)Oc1ccccc1",
        "COC(=O)Oc1ccccc1", "CC(=O)OOC1=CC=CC=C1", "CC(=O)O",
    ])


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("arm", ["CC", "CC(C)"])
@pytest.mark.parametrize("trace", [False, True])
def test_four_operations_keep_the_original_acyl_arm_until_release(mode, arm, trace):
    feed = Chem.CanonSmiles(arm + "C(=O)Oc1ccc(O)cc1C")
    route = octk.plan_retrosynthesis(
        "CC1Cc2cc(O)c(C)cc2O1", [feed, "C=CCBr"], max_steps=4, max_nodes=30,
        first_match=True, carbon_stock=trace, review_competition=True, search=mode, show=False)
    first, second, third, last = route["steps"].itertuples()
    assert [first.reaction, second.reaction, third.reaction, last.reaction] == [
        "phenol Williamson synthesis", _CLAISEN, _CLOSURE, "ester hydrolysis"]
    assert len(second.other_products) == 1 and second.selectivity == "unranked"
    assert route["competition"].iloc[1].alternative_sets == second.other_products
    assert last.coproducts == (Chem.CanonSmiles(arm + "C(=O)O"),)
    assert Counter(x[1] for x in last.route_origins.values()) == {feed: 7, "C=CCBr": 3}


@pytest.mark.parametrize("name", ["Clemmensen reduction", "Wolff-Kishner reduction"])
@pytest.mark.parametrize("feed,target,allowed", [
    ("C=CC(=O)c1ccccc1", "C=CCc1ccccc1", False),
    ("O=C1C=CCCC1", "C1=CCCCC1", False),
    ("C=CCC(=O)c1ccccc1", "C=CCCc1ccccc1", True),
    ("CC(=O)c1ccccc1", "CCc1ccccc1", True),
])
def test_generic_deoxygenation_cannot_guarantee_enone_selectivity(name, feed, target, allowed):
    # The direct net transformation exists even when route search must abstain.
    assert (target,) in octk.reaction_outcomes(feed, name)["outcomes"]
    assert bool(_step((feed,), name, target, "Check conjugation")) == allowed
