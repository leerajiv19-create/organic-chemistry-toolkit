"""Oxalate carbon retention, N-H drawings, and alternative hydrazine attack."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._oxalate_routes import _ACYL, _HYDRAZIDE, _RING


def atoms(*smiles):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in smiles
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def plan(target, feeds, depth, **kwargs):
    return octk.plan_retrosynthesis(
        target, feeds, max_steps=depth, max_nodes=30, stock_only=True, first_match=True,
        strict_stereo=True, carbon_stock=True, review_competition=True, show=False, **kwargs)


@pytest.mark.parametrize("name,arm", [(_ACYL[0], "C"), (_ACYL[1], "CC")])
def test_symmetric_donor_is_one_outcome_until_one_end_is_labelled(name, arm):
    ketone = "[13CH3]C(=[18O])c1ccccc1"
    donor = arm + "OC(=O)C(=O)O" + arm
    labelled = donor.replace("OC(", "O[13C](")
    assert len(octk.reaction_outcomes(ketone, name, donor)["outcomes"]) == 1
    report = octk.reaction_outcomes(ketone, name, labelled)
    assert not report["major_outcomes"]
    expected = {tuple(sorted((arm + "O", Chem.CanonSmiles(arm + "O" + core + "[13CH2]C(=[18O])c1ccccc1"))))
                for core in ("[13C](=O)C(=O)", "C(=O)[13C](=O)")}
    assert set(report["outcomes"]) == expected
    for group in expected:
        assert atoms(*group) == atoms(ketone, labelled)
    mol = Chem.MolFromSmiles(labelled)
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    assert set(octk.reaction_outcomes(ketone, name, reverse)["outcomes"]) == expected


def test_labelled_hydrazine_and_ketone_waters_distinguish_attack_sites():
    feed = "CCOC(=O)C(=O)[13CH2]C(=[18O])c1ccccc1"
    donor = "N[15NH2]"
    rings = octk.reaction_outcomes(feed, _RING, donor)
    opened = octk.reaction_outcomes(feed, _HYDRAZIDE, donor)
    assert not rings["major_outcomes"] and not opened["major_outcomes"]
    assert len(rings["outcomes"]) == 4  # two N-label placements x two N-H drawings
    assert len(opened["outcomes"]) == 2
    for group in rings["outcomes"]:
        assert "O" in group and "[18OH2]" in group
        assert "[13cH]" in max(group, key=len)
        assert atoms(*group) == atoms(feed, donor)
    for group in opened["outcomes"]:
        assert "CCO" in group and "[18O]" in max(group, key=len)
        assert atoms(*group) == atoms(feed, donor)


@pytest.mark.parametrize("reaction,substrate,donor", [
    (_ACYL[0], "CC(=O)c1ccccc1", "CCOC(=O)C(=O)OCC"),
    (_ACYL[1], "CC(=O)c1ccccc1", "COC(=O)C(=O)OCC"),
    (_ACYL[1], "CC(=O)c1ccccc1", "CCOC(=O)CC(=O)OCC"),
    (_ACYL[1], "CC(=O)c1ccccc1", "CCOC(=O)C(=O)OCC.O"),
    (_ACYL[1], "CC(=O)c1ccc(O)cc1", "CCOC(=O)C(=O)OCC"),
    (_ACYL[1], "CC(=O)c1ccc(C(C)=O)cc1", "CCOC(=O)C(=O)OCC"),
    (_ACYL[1], "CCC(=O)c1ccccc1", "CCOC(=O)C(=O)OCC"),
    (_RING, "CCOC(=O)CC(=O)c1ccccc1", "NN"),
    (_RING, "CCOC(=O)C(=O)CC(=O)c1ccccc1", "CNN"),
    (_RING, "CCOC(=O)C(=O)CC(=O)c1ccccc1", "NN.O"),
    (_RING, "CCOC(=O)C(=O)CC(=O)c1ccc(C=O)cc1", "NN"),
    (_HYDRAZIDE, "OC(=O)C(=O)CC(=O)c1ccccc1", "NN"),
    (_HYDRAZIDE, "CCOC(=O)C(=O)CC(=O)c1ccccc1", "N"),
])
def test_scope_excludes_unmatched_donors_and_competing_sites(reaction, substrate, donor):
    assert not octk.reaction_outcomes(substrate, reaction, donor)["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_both_tautomers_replay_the_same_precursors_and_keep_remote_stereo(tag):
    ring = f"c2ccc([C{tag}H](F)C)cc2"
    feed = Chem.CanonSmiles("COC(=O)C(=O)CC(=O)" + ring)
    products = {Chem.CanonSmiles(f"COC(=O)c1cc(-{ring}){end}1") for end in ("[nH]n", "n[nH]")}
    assert {tuple(sorted((s, "O", "O"))) for s in products} == set(
        octk.reaction_outcomes(feed, _RING, "NN")["outcomes"])
    for target in products:
        assert any(r["forward_reaction"] == _RING and r["forward_status"] == "exact_match"
                   and set(r["precursors"]) == {feed, "NN"}
                   for r in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("arm,acyl", [("C", _ACYL[0]), ("CC", _ACYL[1])])
def test_full_route_traces_both_oxalate_carbons_and_separates_rivals(mode, arm, acyl):
    stock = ["CC(=O)c1ccccc1", arm + "OC(=O)C(=O)O" + arm, "NN"]
    target = "O=Cc1cc(-c2ccccc2)n[nH]1"
    route = plan(target, stock, 4, search=mode)
    first, ring, reduction, last = route["steps"].itertuples()
    assert [first.reaction, ring.reaction, reduction.reaction, last.reaction] == [
        acyl, _RING, "LiAlH4 ester reduction", "PCC primary alcohol oxidation"]
    assert first.coproducts == reduction.coproducts == (arm + "O",)
    assert ring.coproducts == ("O", "O") and ring.selectivity == "unranked"
    review = route["competition"].iloc[1]
    assert review.alternative_sets + review.condition_alternatives == ring.other_products
    assert review.condition_alternatives == ((arm + "O", "NNC(=O)C(=O)CC(=O)c1ccccc1"),)
    assert Counter(v[1] for v in last.route_origins.values()) == {stock[0]: 8, stock[1]: 2}
    oxalate = Chem.MolFromSmiles(stock[1])
    assert {v[2] for v in last.route_origins.values() if v[1] == stock[1]} == {
        i for i, _ in oxalate.GetSubstructMatches(Chem.MolFromSmarts("C=O"))}


def test_partial_reduction_requires_protic_site_review():
    for nitrogen, allowed in (("[nH]", False), ("n(C)", True)):
        tail = f"c1cc(-c2ccccc2)n{nitrogen}1"
        r = plan("O=C" + tail, ["CCOC(=O)" + tail], 1, final_reaction="DIBAL-H ester reduction")
        assert bool(r["found"]) == allowed


def test_reverse_search_cannot_exchange_ester_arms_silently():
    target = "CCOC(=O)c1cc(-c2ccccc2)n[nH]1"
    for donor in ("CCOC(=O)C(=O)OCC", "COC(=O)C(=O)OC", "CCOC(=O)C(=O)OC"):
        r = plan(target, ["CC(=O)c1ccccc1", donor, "NN"], 2, forward_depth=0)
        assert bool(r["found"]) == (donor == "CCOC(=O)C(=O)OCC")


def test_hydrazide_target_still_exposes_both_competing_ring_drawings():
    ester = "CCOC(=O)C(=O)CC(=O)c1ccccc1"
    route = plan("NNC(=O)C(=O)CC(=O)c1ccccc1", [ester, "NN"], 1)
    step, = route["steps"].itertuples()
    assert step.reaction == _HYDRAZIDE and step.coproducts == ("CCO",)
    review = route["competition"].iloc[0]
    assert review.condition_alternatives == step.other_products
    assert len(step.other_products) == 2 and all(g.count("O") == 2 for g in step.other_products)
