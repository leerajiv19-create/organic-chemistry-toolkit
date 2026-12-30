import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _methyl513 as p


@pytest.mark.parametrize("substrate,products", [
    ("Nc1ccc(O)cc1", ("Nc1ccc(OC)cc1", "CNc1ccc(O)cc1")),
    ("Cc1cc(O)ccc1O", ("Cc1cc(OC)ccc1O", "Cc1cc(O)ccc1OC")),
    ("Oc1ccc(O)cc1", ("COc1ccc(O)cc1",)),
])
def test_one_methylation_only(substrate, products):
    donor = "COS(=O)(=O)OC"
    result = octk.reaction_outcomes(substrate, p._METHYL, donor)
    assert set(result["outcomes"]) == {
        tuple(sorted(map(Chem.CanonSmiles, (product, "COS(=O)(=O)O")))) for product in products}
    assert not result["major_outcomes"]
    for product in products:
        assert any(c["forward_reaction"] == p._METHYL and c["forward_status"] == "exact_match"
                   and set(c["precursors"]) == set(map(Chem.CanonSmiles, (substrate, donor)))
                   for c in octk.retrosynthesis(product, return_details=True))


def test_donor_arms_and_nitrogen_label():
    out = octk.reaction_outcomes("[15NH2]c1ccc([18OH])cc1", p._METHYL, "COS(=O)(=O)O[13CH3]")
    assert len(out["outcomes"]) == 4
    for group in out["outcomes"]:
        assert sum(s.count("13C") for s in group) == 1
        assert sum(s.count("15N") for s in group) == 1
        assert sum(s.count("18O") for s in group) == 1


@pytest.mark.parametrize("substrate", ["OCCO", "NCCO", "Nc1ccc(N)cc1", "Oc1cc(O)cc(O)c1",
                                       "Oc1ccc(S)cc1", "Oc1ccc(NC)cc1"])
def test_scope(substrate):
    assert not octk.reaction_outcomes(substrate, p._METHYL, "COS(=O)(=O)OC")["outcomes"]


@pytest.mark.parametrize("name,tail", tuple(zip(p._SITES, ("OS(=O)(=O)C", "OS(=O)(=O)c1ccc(C)cc1"))))
def test_n_and_s_capture(name, tail):
    feed = "[15NH2]c1ccccc1[34SH]"
    partner = "C[C@H](F)C[13CH2]" + tail
    products = ("C[C@H](F)C[13CH2][34S]c1ccccc1[15NH2]", "C[C@H](F)C[13CH2][15NH]c1ccccc1[34SH]")
    out = octk.reaction_outcomes(feed, name, partner)
    assert set(out["outcomes"]) == {tuple(sorted(map(Chem.CanonSmiles, (goal, tail)))) for goal in products}
    assert not out["major_outcomes"]
    for goal in products:
        assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
                   and set(c["precursors"]) == set(map(Chem.CanonSmiles, (feed, partner)))
                   for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["Sc1ccccc1S", "Nc1ccccc1N", "NCCS", "Nc1cc(S)ccc1O"])
def test_exclude_wrong_donor(feed):
    assert not octk.reaction_outcomes(feed, p._SITES[0], "CCOS(=O)(=O)C")["outcomes"]
