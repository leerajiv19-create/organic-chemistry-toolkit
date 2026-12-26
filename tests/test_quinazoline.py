"""Directed bromine capture, fused-ring assembly and exact structural inputs."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _AMINE_ANHYDRIDE
from organic_chemistry_toolkit._quinazoline import _BROMINE, _RING


def atoms(*structures):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for s in structures for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def test_bromine_positions_and_isotopes_are_independent():
    substrate = "COc1ccccc1"
    donor = "[79Br][81Br]"
    expected = set()
    for retained, lost in ((79, 81), (81, 79)):
        for structure in ("COc1ccccc1{}", "COc1ccc({})cc1"):
            ring = Chem.CanonSmiles(structure.format(f"[{retained}Br]"))
            expected.add(tuple(sorted((ring, f"[{lost}BrH]"))))
    report = octk.reaction_outcomes(substrate, _BROMINE, donor)
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == expected
    for group in expected:
        assert atoms(*group) == atoms(substrate, donor)
    assert len(octk.reaction_outcomes(substrate, _BROMINE, "BrBr")["outcomes"]) == 2


@pytest.mark.parametrize("feed,count", [
    ("COc1ccc(C=O)cc1", 1), ("COc1ccccc1OC", 2), ("COc1cc(OC)cc(OC)c1", 1),
    ("COc1ccc(C=O)c(F)c1", 2), ("COc1c(F)cc(C=O)cc1F", 0),
])
def test_count_products_instead_of_directors_or_matches(feed, count):
    mol = Chem.MolFromSmiles(feed)
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    groups = octk.reaction_outcomes(feed, _BROMINE, "BrBr")["outcomes"]
    assert len(groups) == count
    assert set(octk.reaction_outcomes(reverse, _BROMINE, "BrBr")["outcomes"]) == set(groups)


@pytest.mark.parametrize("feed,donor", [
    ("COc1ccccc1", "Br"), ("COc1ccccc1", "[Br-]"), ("COc1ccccc1", "BrCl"),
    ("COc1ccccc1", "BrBr.O"), ("Oc1ccccc1", "BrBr"), ("c1ccccc1", "BrBr"),
    ("COc1ccc(N)cc1", "BrBr"), ("COc1ccc(C=C)cc1", "BrBr"),
    ("COc1ccc(C(C)=O)cc1", "BrBr"), ("COc1cc(C=O)cc(C=O)c1", "BrBr"),
])
def test_no_implicit_bromine_or_unreviewed_competitors(feed, donor):
    assert not octk.reaction_outcomes(feed, _BROMINE, donor)["outcomes"]


def test_labelled_guanidine_and_aldehyde_keep_distinct_origins():
    feed = "[18O]=[13CH]c1cc(Br)ccc1[19F]"
    donor = "[15NH2][13C](=[14NH])N"
    report = octk.reaction_outcomes(feed, _RING, donor)
    assert not report["major_outcomes"]
    expected = {Chem.CanonSmiles(s) for s in (
        "N[13c]1[15n][13cH]c2cc(Br)ccc2[14n]1",
        "[15NH2][13c]1n[13cH]c2cc(Br)ccc2[14n]1",
    )}
    assert {tuple(sorted((p, "[18OH2]", "[19FH]"))) for p in expected} == set(report["outcomes"])
    for group in report["outcomes"]:
        assert atoms(*group) == atoms(feed, donor)


@pytest.mark.parametrize("feed,donor", [
    ("O=Cc1cccc(F)c1", "N=C(N)N"), ("O=Cc1ccc(F)cc1", "N=C(N)N"),
    ("O=Cc1ccccc1Cl", "N=C(N)N"), ("CC(=O)c1ccccc1F", "N=C(N)N"),
    ("O=Cc1ccccc1F", "NC(N)=O"), ("O=Cc1ccccc1F", "CNC(N)=N"),
    ("O=Cc1ccccc1F", "N=C(N)N.O"), ("O=Cc1ccccc1F", "NC(N)=[NH2+]"),
    ("O=Cc1ccc(F)cc1F", "N=C(N)N"), ("O=Cc1c(Br)cccc1F", "N=C(N)N"),
    ("O=Cc1ccc(C=O)cc1F", "N=C(N)N"), ("O=Cc1ccc(CBr)cc1F", "N=C(N)N"),
])
def test_annulation_requires_adjacent_handles_and_free_guanidine(feed, donor):
    assert not octk.reaction_outcomes(feed, _RING, donor)["outcomes"]


def test_inequivalent_ortho_fluorides_give_two_ring_orientations():
    feed = "O=Cc1c(F)c(C)ccc1F"
    report = octk.reaction_outcomes(feed, _RING, "N=C(N)N")
    assert not report["major_outcomes"]
    assert len(report["outcomes"]) == 2
    for group in report["outcomes"]:
        assert atoms(*group) == atoms(feed, "N=C(N)N")
        assert "F" in group and "O" in group
        ring = max(group, key=len)
        assert any(r["forward_reaction"] == _RING and r["forward_status"] == "exact_match"
                   and set(r["precursors"]) == {Chem.CanonSmiles(feed), "N=C(N)N"}
                   for r in octk.retrosynthesis(ring, return_details=True))


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_retained_remote_stereo_and_bromide(tag):
    side = f"C[C{tag}H](F)CO"
    target = Chem.CanonSmiles(side + "c1cc2nc(N)ncc2cc1Br")
    feed = side + "c1cc(F)c(C=O)cc1Br"
    assert octk.reaction_outcomes(feed, _RING, "N=C(N)N")["outcomes"] == [
        tuple(sorted((target, "O", "F")))]
    assert any(r["forward_reaction"] == _RING and r["forward_status"] == "exact_match"
               and Chem.CanonSmiles(feed) in r["precursors"]
               for r in octk.retrosynthesis(target, return_details=True))


_TARGET = "CCOc1cc2nc(NC(=O)CC)ncc2cc1Br"
_FEEDS = ["CCOc1ccc(C=O)c(F)c1", "BrBr", "N=C(N)N", "CCC(=O)OC(=O)CC"]


def plan(depth, **kwargs):
    return octk.plan_retrosynthesis(
        _TARGET, _FEEDS, max_steps=depth, max_nodes=30, first_match=True,
        stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
        show=False, **kwargs)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("forward", [0, 1])
def test_three_steps_replay_both_directed_sites_and_count_each_carbon(mode, forward):
    result = plan(3, search=mode, forward_depth=forward)
    first, ring, last = result["steps"].itertuples()
    assert [first.reaction, ring.reaction, last.reaction] == [_BROMINE, _RING, _AMINE_ANHYDRIDE]
    assert first.inputs == tuple(_FEEDS[:2]) and first.coproducts == ("Br",)
    assert first.selectivity == "unranked"
    assert first.other_products == (("Br", "CCOc1ccc(C=O)c(F)c1Br"),)
    assert result["competition"].iloc[0].alternative_sets == first.other_products
    assert ring.inputs == (first.product, _FEEDS[2]) and ring.coproducts == ("F", "O")
    assert last.inputs == (ring.product, _FEEDS[3]) and last.coproducts == ("CCC(=O)O",)
    assert Counter(v[1] for v in last.route_origins.values()) == {_FEEDS[0]: 9, _FEEDS[2]: 1, _FEEDS[3]: 3}


def test_search_budget_and_exclusions_are_respected():
    assert not plan(2)["found"]
    assert not plan(3, exclude=[_RING])["found"]
    assert not plan(3, exclude=[_BROMINE, "aromatic bromination"])["found"]


@pytest.mark.parametrize("partner,exclude,explicit", [
    ("BrBr", [], True), ("BrBr", [_BROMINE], False), ("[Br-]", [], False),
])
def test_generic_reagent_fallback_does_not_claim_a_bromide_feed(partner, exclude, explicit):
    result = octk.plan_retrosynthesis(
        "COc1ccc(Br)cc1", ["COc1ccccc1", partner], exclude=exclude,
        max_steps=1, first_match=True, carbon_stock=True, show=False)
    step, = result["steps"].itertuples()
    if explicit:
        assert step.reaction == _BROMINE and step.inputs == ("COc1ccccc1", "BrBr")
    else:
        assert step.reaction == "aromatic bromination" and step.inputs == ("COc1ccccc1",)
