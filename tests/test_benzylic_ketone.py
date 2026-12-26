"""Symmetry, atom retention, competing ends and explicit anhydride transfers."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _AMINE_ANHYDRIDE
from organic_chemistry_toolkit._benzylic_ketone import _OXIDATION


def plan(target, feeds, depth=2, **kwargs):
    return octk.plan_retrosynthesis(
        target, feeds, max_steps=depth, max_nodes=30, first_match=True, strict_stereo=True,
        stock_only=True, carbon_stock=True, review_competition=True, show=False, **kwargs)


def atoms(smiles):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for a in Chem.AddHs(Chem.MolFromSmiles(smiles)).GetAtoms())


@pytest.mark.parametrize("size", [3, 4, 5])
def test_symmetric_ends_are_distinct_only_after_labelling(size):
    ring = "c1ccc2c(c1)"
    bridge = "C" * (size - 1)
    plain = ring + "C" + bridge + "2"
    assert octk.reaction_outcomes(plain, _OXIDATION)["outcomes"] == [
        (Chem.CanonSmiles(ring + "C(=O)" + bridge + "2"),)]
    feed = ring + "[13CH2]" + bridge + "2"
    report = octk.reaction_outcomes(feed, _OXIDATION, explain=True)
    expected = {Chem.CanonSmiles(ring + end) for end in (
        "[13C](=O)" + bridge + "2", "[13CH2]" + bridge + "2=O")}
    assert {group[0] for group in report["outcomes"]} == expected
    assert not report["major_outcomes"]
    for row in report["ranked_outcomes"]:
        product, = row["products"]
        assert atoms(feed) + atoms("O=O") == atoms(product) + atoms("O")
        changes = row["why"]["changes"]
        origins, = changes["product_origins"]
        assert origins.count(None) == 1
        mol = Chem.MolFromSmiles(product)
        carbon, oxygen = mol.GetSubstructMatch(Chem.MolFromSmarts("C=O"))
        assert origins[oxygen] is None
        assert origins[carbon] == changes["template_sites"][1]
        assert any(r["forward_reaction"] == _OXIDATION and r["forward_status"] == "exact_match"
                   and r["precursors"] == (Chem.CanonSmiles(feed),)
                   for r in octk.retrosynthesis(product, return_details=True))


@pytest.mark.parametrize("feed", [
    "CCc1ccccc1", "c1ccc2c(c1)CC2", "c1ccc2c(c1)CCCCCC2", "c1ccc2c(c1)CC=CC2",
    "c1ccc2c(c1)COCC2", "c1ccc2c(c1)CC(C)CC2", "O=C1CCCc2ccccc21",
    "Nc1ccc2c(c1)CCCC2", "Oc1ccc2c(c1)CCCC2", "CSc1ccc2c(c1)CCCC2",
    "Cc1ccc2c(c1)CCCC2", "O=Cc1ccc2c(c1)CCCC2", "ClC(=O)c1ccc2c(c1)CCCC2",
    "c1ccc2c(c1)CCCC2.CC(C)=O", "CC(C)=O",
])
def test_no_unsupported_oxidation(feed):
    assert not octk.reaction_outcomes(feed, _OXIDATION)["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_stereo_and_ring_positions_survive_atom_reordering(tag):
    core = f"C[C{tag}H](F)C(=O)Nc1ccc2c(c1)"
    mol = Chem.MolFromSmiles(core + "CCC2")
    expected = {(Chem.CanonSmiles(core + bridge),) for bridge in ("C(=O)CC2", "CCC2=O")}
    for order in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert set(octk.reaction_outcomes(order, _OXIDATION)["outcomes"]) == expected


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("forward", [0, 1])
def test_both_positions_replay_and_neither_is_favored(mode, forward):
    amine = "Nc1ccc2c(c1)CCCC2"
    anhydride = "CC(=O)OC(C)=O"
    targets = {Chem.CanonSmiles("CC(=O)" + amine[:-5] + bridge)
               for bridge in ("C(=O)CCC2", "CCCC2=O")}
    for target in targets:
        route = plan(target, [amine, anhydride], search=mode, forward_depth=forward)
        first, last = route["steps"].itertuples()
        assert first.reaction == _AMINE_ANHYDRIDE and first.coproducts == ("CC(=O)O",)
        assert last.reaction == _OXIDATION and last.inputs == (first.product,)
        assert "O2" in last.conditions and "NHPI" in last.conditions
        assert last.selectivity == "unranked"
        assert last.other_products == ((next(iter(targets - {target})),),)
        assert route["competition"].iloc[1].alternative_sets == last.other_products
        assert Counter(v[1] for v in last.route_origins.values()) == {amine: 10, anhydride: 2}


@pytest.mark.parametrize("exclude", [_AMINE_ANHYDRIDE, _OXIDATION])
def test_shortcuts_cannot_replace_excluded_operations(exclude):
    assert not plan("CC(=O)Nc1ccc2c(c1)C(=O)CCC2",
                    ["Nc1ccc2c(c1)CCCC2", "CC(=O)OC(C)=O", "CC(C)=O"], exclude=exclude)["found"]


@pytest.mark.parametrize("target,acid", [
    ("C[13C](=O)Nc1ccccc1", "CCC(=O)O"), ("CCC(=O)Nc1ccccc1", "C[13C](=O)O"),
])
def test_mixed_donor_retains_correct_arm_on_prepared_amine(target, acid):
    donor = Chem.CanonSmiles("C[13C](=O)OC(=O)CC")
    stock = [donor, "O=[N+]([O-])c1ccccc1"]
    route = plan(target, stock, forward_depth=0)
    first, second = route["steps"].itertuples()
    assert first.reaction == "aromatic nitro reduction"
    assert second.reaction == _AMINE_ANHYDRIDE and set(second.inputs) == {donor, first.product}
    assert second.coproducts == (Chem.CanonSmiles(acid),)
    assert second.selectivity == "unranked" and len(second.other_products) == 1
    assert not plan("CC(=O)Nc1ccccc1", stock, forward_depth=0)["found"]


@pytest.mark.parametrize("amine,target", [
    ("CCNC", "CC(=O)N(C)CC"), ("[15NH2]c1ccccc1", "CC(=O)[15NH]c1ccccc1"),
])
def test_reverse_only_matching_does_not_require_chloride_stock(amine, target):
    route = plan(target, [amine, "CC(=O)OC(C)=O"], depth=1, forward_depth=0)
    step, = route["steps"].itertuples()
    assert step.reaction == _AMINE_ANHYDRIDE and set(step.inputs) == {amine, "CC(=O)OC(C)=O"}
    assert not plan(target, [amine, "CCC(=O)OC(=O)CC"], depth=1, forward_depth=0)["found"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_structural_match_distinguishes_supplied_and_implicit_acetyl(mode):
    stock = ["O=[N+]([O-])c1ccccc1", "CC(=O)OC(=O)CC"]
    target = "CC(=O)Nc1ccccc1"
    for excluded, missing in (([], 0), ([_AMINE_ANHYDRIDE], 2)):
        result = octk.plan_retrosynthesis(
            target, stock, max_steps=2, max_nodes=30, first_match=True, search=mode,
            carbon_stock=False, stock_only=True, exclude=excluded, show=False)
        assert result["routes"].iloc[0].outside_stock == missing
        last = result["steps"].iloc[-1]
        if excluded:
            assert last.reaction == "aniline acetylation"
        else:
            assert last.reaction == _AMINE_ANHYDRIDE
            assert last.other_products == (("CC(=O)O", "CCC(=O)Nc1ccccc1"),)
    assert not plan(target, stock, search=mode, exclude=[_AMINE_ANHYDRIDE])["found"]


@pytest.mark.parametrize("feed,target", [
    ("NCCO", "CC(=O)NCCO"), ("NCCS", "CC(=O)NCCS"), ("NCCN", "CC(=O)NCCN"),
])
def test_reverse_lookup_does_not_skip_competing_nucleophiles(feed, target):
    assert not plan(target, [feed, "CC(=O)OC(C)=O"], depth=1, forward_depth=0)["found"]
