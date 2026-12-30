"""Single capture is conditional even for equivalent chain ends."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _dihalide502 as rules


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


def test_fused_lactam_replays_both_ends():
    feed = "O=C1COc2ccccc2N1"
    goal = "O=C1COc2ccccc2N1CCCCl"
    step, = plan(goal, "ClCCCI", feed)["steps"].itertuples()
    assert step.coproducts == ("I",)
    assert step.other_products == (group("O=C1COc2ccccc2N1CCCI", "Cl"),)
    assert step.selectivity == "unranked"


def plan(goal, *stock):
    return octk.plan_retrosynthesis(
        goal, list(stock), stock_only=True, carbon_stock=True, strict_stereo=True,
        max_steps=1, forward_depth=0, max_nodes=30, first_match=True,
        review_competition=True, show=False,
    )


@pytest.mark.parametrize("family", list(rules._families()), ids=lambda f: f[0])
def test_examples_and_literal_inverse(family):
    name, _, _, conditions, feeds, products = family
    result = octk.reaction_outcomes(feeds[0], name, feeds[1])
    assert not result["major_outcomes"] and not result["invalid_outcomes"]
    assert result["outcomes"] == [group(*products)]
    assert "cyclization" in conditions
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and group(*c["precursors"]) == group(*feeds)
               for c in octk.retrosynthesis(products[0], return_details=True))


def test_mixed_halides_and_azole_regioisomers():
    feeds = "ClCCBr", "Cc1cc[15nH]n1"
    outcomes = {group(end + "CC" + ring, hx)
                for end, hx in (("Cl", "Br"), ("Br", "Cl"))
                for ring in ("[15n]1ccc(C)n1", "n1[15n]ccc1C")}
    for goal in ("ClCCn1[15n]ccc1C", "BrCC[15n]1ccc(C)n1"):
        step, = plan(goal, *feeds)["steps"].itertuples()
        assert step.check == "exact_match" and step.selectivity == "unranked"
        assert any("cyclization" in text for text in step.cautions)
        assert group(*step.inputs) == group(*feeds)
        assert set(step.other_products) == outcomes - {group(goal, *step.coproducts)}


@pytest.mark.parametrize("donor,residue", [
    ("C[C@H](F)[34SH]", "[34S][C@@H](F)C"),
    ("O=C1CCC[15NH]1", "[15N]1CCCC1=O"),
])
def test_labelled_leaving_group_and_retained_atoms(donor, residue):
    feed = "[37Cl][13CH2]CC[81Br]"
    goal = "[37Cl][13CH2]CC" + residue
    step, = plan(goal, feed, donor)["steps"].itertuples()
    assert step.check == "exact_match" and step.coproducts == ("[81BrH]",)
    assert group(*step.inputs) == group(feed, donor)
    assert set(step.other_products) == {group("[81Br]CC[13CH2]" + residue, "[37ClH]")}
    assert len(step.route_origins) == 3 + donor.count("C")
    assert not plan(goal, feed.replace("[13CH2]", "C"), donor)["found"]


def test_isotope_distinguishes_otherwise_equivalent_ends():
    result = octk.reaction_outcomes("Br[13CH2]CCBr", rules._STEPS[5], "CS")
    assert set(result["outcomes"]) == {
        group("Br[13CH2]CCSC", "Br"), group("BrCC[13CH2]SC", "Br"),
    }


@pytest.mark.parametrize("feed,donor", [
    ("BrCBr", "CS"), ("BrCC(C)CBr", "CS"), ("BrCCOCCCl", "CS"),
    ("BrCC=CCBr", "CS"), ("BrCCC", "CS"), ("BrCCF", "CS"),
    ("BrCCBr", "Sc1ccccc1"), ("BrCCBr", "SCCS"), ("BrCCBr", "NCCS"),
    ("BrCCBr", "CC(N)=O"), ("BrCCBr", "O=C1CCC(=O)N1"),
    ("BrCCBr", "c1cc[nH]c1"), ("BrCCBr", "Cn1ccnc1"),
])
def test_excluded_partners(feed, donor):
    assert not any(octk.reaction_outcomes(feed, name, donor)["outcomes"]
                   for name in rules._STEPS)
