"""Stock identity, competitive sites and independent forward and reverse edits."""
import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _primary_transfer as transfer
from organic_chemistry_toolkit._alcohol_donors import _PHENOL_CARBONATE


def outcomes(name, first, second):
    report = octk.reaction_outcomes(first, name, second, explain=True)
    assert not report["major_outcomes"]
    return set(report["outcomes"])


def group(*products):
    return tuple(sorted(map(Chem.CanonSmiles, products)))


@pytest.mark.parametrize("family", list(transfer._families()), ids=lambda f: f[0])
def test_reverse_reconstructs_both_feeds(family):
    name, _, reverse, _, feeds, expected = family
    assert group(*expected) in outcomes(name, *feeds)
    cuts = ReactionFromSmarts(reverse).RunReactants((Chem.MolFromSmiles(expected[0]),))
    assert tuple(map(Chem.CanonSmiles, feeds)) in {
        tuple(map(Chem.MolToSmiles, row)) for row in cuts}


def test_asymmetric_pyrazole_two_distinct_unranked_n_sites():
    paths = set().union(*(outcomes(n, "C[13CH2]Br", "Cc1cc[nH]n1") for n in transfer._N[:3]))
    assert paths == {group("C[13CH2]n1ccc(C)n1", "Br"), group("C[13CH2]n1nccc1C", "Br")}


def test_nitro_is_not_an_amine_but_free_amine_still_competes():
    assert outcomes(transfer._N[0], "BrCc1cccc([N+](=O)[O-])c1", "c1cc[nH]c1") == {
        group("O=[N+]([O-])c1cccc(Cn2cccc2)c1", "Br")}
    for partner in ("BrCc1cccc(N(C)C)c1", "BrCc1cccc([N+](C)(C)C)c1"):
        assert not outcomes(transfer._N[0], partner, "c1cc[nH]c1")


@pytest.mark.parametrize("partner", ["CC(C)Br", "CC(C)(C)CBr", "C=CBr", "BrCCCBr", "NCCBr",
                                     "OCCCBr", "CCBr.CCBr", "BrCCOS(=O)(=O)C"])
def test_primary_donor_or_competition_exclusions(partner):
    assert not outcomes(transfer._N[0], partner, "c1ccc2[nH]ccc2c1")


def test_retained_chloride_and_single_thiol():
    assert outcomes(transfer._S[-1], "Cc1ccc(S)cc1", "ClCCCCBr") == {
        group("Cc1ccc(SCCCCCl)cc1", "Br")}
    for bad in ("ClCCBr", "ClCC(Br)C", "BrCCCBr", "ClCCCI"):
        assert not outcomes(transfer._S[-1], "Sc1ccccc1", bad)
    assert not outcomes(transfer._S[-1], "Sc1ccccc1S", "ClCCCBr")


def test_phenol_retains_both_oxygens_and_remote_hand():
    expected = "C[C@H](CC)O[13C](=O)[18O]c1ccc(F)cc1"
    assert outcomes(_PHENOL_CARBONATE, "[18OH]c1ccc(F)cc1", "C[C@H](CC)O[13C](=O)Cl") == {
        group(expected, "Cl")}
    for bad in ("Oc1ccccc1O", "Nc1ccccc1O", "Oc1ccccc1S", "COc1ccccc1", "OCCc1ccccc1"):
        assert not outcomes(_PHENOL_CARBONATE, bad, "CCOC(=O)Cl")


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_gabriel_exact_stocks_release_and_trace(mode):
    stock = ["CCOC[C@@H](C)COS(=O)(=O)C", "O=C1NC(=O)c2ccccc21"]
    result = octk.plan_retrosynthesis("CCOC[C@@H](C)CN", stock, search=mode,
                                      max_steps=2, first_match=True, stock_only=True,
                                      carbon_stock=True, review_competition=True, show=False)
    alkylation, release = result["steps"].itertuples()
    assert alkylation.reaction == transfer._GABRIEL[3]
    assert release.reaction == "phthalimide hydrazinolysis"
    assert len(release.route_origins) == 6
    assert {ref[1] for ref in release.route_origins.values()} == {Chem.CanonSmiles(stock[0])}
