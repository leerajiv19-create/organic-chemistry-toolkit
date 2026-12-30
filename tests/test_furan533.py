"""Furan activation cannot disappear into an assumed electrophile or workup."""
import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _furan533 as f


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


@pytest.mark.parametrize("family", list(f._families()), ids=lambda row: row[0])
def test_exact_forward_and_reverse(family):
    name, _, _, _, feeds, products = family
    r = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert group(*products) in r["outcomes"] and not r["invalid_outcomes"]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and group(*c["precursors"]) == group(*feeds)
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("feed", ["Cc1ccco1", "Brc1ccco1", "c1ccc2occc2c1", "c1ccsc1"])
def test_parent_furan_only(feed):
    assert not octk.reaction_outcomes(feed, f._METALATE)["outcomes"]


@pytest.mark.parametrize("feed", ["ClCc1ccccc1", "BrCCc1ccccc1", "CC(Br)c1ccccc1",
                                  "BrCc1ccccc1Br", "BrCc1ccccc1O", "BrCc1ccccc1C=O",
                                  "BrCc1ccccc1C#N", "BrCc1ccccc1C(=O)OC"])
def test_capture_scope(feed):
    assert not octk.reaction_outcomes("[Li]c1ccco1", f._BENZYL, feed)["outcomes"]


def test_carbon_and_leaving_group_labels():
    result = octk.reaction_outcomes("[Li]c1ccco1", f._BENZYL, "[81Br][13CH2]c1ccccc1")
    assert result["outcomes"] == [group("c1ccc([13CH2]c2ccco2)cc1", "[Li][81Br]")]
    r = octk.reaction_outcomes("c1ccoc1", f._BROMINE, "[79Br][81Br]")
    assert not r["major_outcomes"]
    assert set(r["outcomes"]) == {
        group(kept + ring, lost) for ring in ("c1ccco1", "c1ccoc1")
        for kept, lost in (("[79Br]", "[81BrH]"), ("[81Br]", "[79BrH]"))}


@pytest.mark.parametrize("feed", ["O=Cc1ccco1", "C=Cc1ccco1", "Oc1ccc(-c2ccco2)cc1",
                                  "c1ccc2occc2c1", "c1ccsc1", "c1ccoc1-c1ccco1"])
def test_bromination_limits(feed):
    assert not octk.reaction_outcomes(feed, f._BROMINE, "BrBr")["outcomes"]


def test_separate_activation_and_exact_donors():
    goal = "Cc1ccc(Cc2ccc(Br)o2)cc1"
    stock = ["Cc1ccc(CBr)cc1", "c1ccoc1", "BrBr"]
    def plan(n, feeds):
        return octk.plan_retrosynthesis(goal, feeds, max_steps=n, max_nodes=30, stock_only=True,
            first_match=True, carbon_stock=True, show=False, final_reaction=f._BROMINE)
    route = plan(3, stock)
    assert tuple(route["steps"]["reaction"]) == f._STEPS
    assert len(route["steps"].iloc[-1].other_products) == 2
    assert not plan(2, stock)["found"]
    assert not plan(3, stock[:-1])["found"]
