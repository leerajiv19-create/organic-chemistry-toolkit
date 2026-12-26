"""Unranked ring sites, mapped aroyl transfer and exact-stock replay."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _pyrrole_acylation as acyl


NAME, = acyl._STEPS
DONOR = "O=C(Cl)c1ccc(F)cc1"
PYRROLE = "Cn1cccc1"


def outcomes(pyrrole, donor):
    result = octk.reaction_outcomes(pyrrole, NAME, donor, explain=True)
    assert not result["invalid_outcomes"]
    assert not result["major_outcomes"]
    assert all(row["label"] == "unranked" for row in result["ranked_outcomes"])
    return set(result["outcomes"])


def group(*xs):
    return tuple(sorted(map(Chem.CanonSmiles, xs)))


@pytest.mark.parametrize("tail", ["", "C(=O)O", "C(=O)C", "C(=O)c1ccccc1"])
def test_distinct_sites_and_reverse_stock(tail):
    feeds = (PYRROLE + tail, DONOR)
    ac = "(C(=O)c2ccc(F)cc2)"
    rings = ["Cn1c" + ac + "ccc1", "Cn1cc" + ac + "cc1", "Cn1ccc" + ac + "c1"]
    observed = outcomes(*feeds)
    assert observed == {group(ring + tail, "Cl") for ring in rings}
    assert len(observed) == (3 if tail else 2)
    reverse = ReactionFromSmarts(next(acyl._families())[2])
    for row in observed:
        main, = set(row) - {"Cl"}
        cuts = reverse.RunReactants((Chem.MolFromSmiles(main),))
        # A second benzoyl group can itself provide an alternative cut.
        assert tuple(map(Chem.CanonSmiles, feeds)) in {
            tuple(map(Chem.MolToSmiles, cut)) for cut in cuts}


def test_only_open_site_preserves_labels_and_remote_stereo():
    observed = outcomes("CC[C@H](C)n1c(C)c(C)[13cH]c1C", "[18O]=[13C]([37Cl])c1ccc(Cl)cc1")
    assert observed == {group("CC[C@H](C)n1c(C)c(C)[13c]([13C](=[18O])c2ccc(Cl)cc2)c1C",
                              "[37ClH]")}


@pytest.mark.parametrize("feed", [
    "c1cc[nH]c1", "O=C(C)n1cccc1", "c1ccccc1-n1cccc1", "Cn1ccnc1", "Cn1ccc2ccccc21",
    "Cn1c(C)c(C)c(C)c1C", "OC(C)n1cccc1", "NCCn1cccc1", "Cn1cccc1C(=O)[O-]",
    "Cn1cccc1C=O", "Cn1cccc1C(=O)Cl", "Cn1cccc1C(=O)OC", "Cn1cccc1.C",
])
def test_wrong_or_incompatible_ring(feed):
    assert not outcomes(feed, DONOR)


@pytest.mark.parametrize("feed", [
    "CC(=O)Cl", "O=C(Cl)Cc1ccccc1", "O=C(O)c1ccccc1", "O=C(Br)c1ccccc1",
    "O=C(Cl)c1ccc(C(=O)Cl)cc1", "O=C(Cl)c1ccc(O)cc1", "O=C(Cl)c1ccc(N)cc1",
    "O=C(Cl)c1ccc(S)cc1", "O=C(Cl)c1ccc(CBr)cc1", "O=C(Cl)c1ccncc1",
])
def test_wrong_or_competing_donor(feed):
    assert not outcomes(PYRROLE, feed)


def test_exact_stock_and_carbon_origins():
    stock = [PYRROLE + "C(=O)O", DONOR]
    target = "Cn1cc(C(=O)c2ccc(F)cc2)cc1C(=O)O"
    options = dict(search="guided", max_steps=1, stock_only=True, carbon_stock=True,
                   review_competition=True, show=False)
    result = octk.plan_retrosynthesis(target, stock, **options)
    step, = result["steps"].itertuples()
    assert step.reaction == NAME and step.coproducts == ("Cl",)
    assert step.selectivity == "unranked" and step.alternatives == 2
    assert Counter(v[1] for v in step.route_origins.values()) == dict(
        zip(map(Chem.CanonSmiles, stock), (6, 7)))
    assert not octk.plan_retrosynthesis(target, [stock[0], "O=C(Cl)c1ccccc1"], **options)["found"]


def test_chloroacetyl_is_conditional_not_general_alkyl_halide_tolerance():
    target = "CCn1cc(C(=O)c2ccc(F)cc2)cc1C(=O)CCl"
    result = octk.plan_retrosynthesis(target, ["CCn1cccc1C(=O)CCl", DONOR], max_steps=1,
                                      stock_only=True, carbon_stock=True, show=False)
    step, = result["steps"].itertuples()
    assert "chloroacetyl survival" in str(step.cautions)
    assert step.alternatives == 2
    for tail in ("CCl", "C(=O)CBr", "C(=O)CCCl"):
        assert not outcomes(PYRROLE + tail, DONOR)


def test_free_acid_requires_separate_checks_during_acylation_and_reduction():
    result = octk.plan_retrosynthesis(
        "CCn1cc(C(O)c2ccc(F)cc2)cc1C(=O)O", ["CCn1cccc1C(=O)O", DONOR],
        max_steps=2, stock_only=True, first_match=True, carbon_stock=True, show=False)
    acylation, reduction = result["steps"].itertuples()
    assert "mixed anhydride" in str(acylation.cautions)
    assert "carboxylate before reduction" in str(reduction.cautions)
