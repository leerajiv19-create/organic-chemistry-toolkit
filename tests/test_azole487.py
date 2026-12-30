"""Exact azole deprotection cuts and replay."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _azole487 as a


def group(*products):
    return tuple(sorted(map(Chem.CanonSmiles, products)))


def plan(target, stock, rule):
    return octk.plan_retrosynthesis(
        target, [stock], final_reaction=rule, max_steps=1, forward_depth=1, max_nodes=30,
        stock_only=True, carbon_stock=True, strict_stereo=True, review_competition=True,
        first_match=True, show=False,
    )


@pytest.mark.parametrize("rule,forward,reverse,note,feeds,products", list(a._families()), ids=a._STEPS)
def test_examples_full_atom_recovery_and_reverse(rule, forward, reverse, note, feeds, products):
    feed, = feeds
    mol = Chem.MolFromSmiles(feed)
    rows = rdChemReactions.ReactionFromSmarts(forward).RunReactants((mol,))
    assert rows
    for row in rows:
        assert Counter(atom.GetIntProp("react_atom_idx") for m in row for atom in m.GetAtoms()
                       if atom.HasProp("react_atom_idx")) == Counter(range(mol.GetNumAtoms()))
    assert octk.reaction_outcomes(feed, rule)["outcomes"] == [group(*products)]
    assert any(cut["forward_reaction"] == rule and cut["forward_status"] == "exact_match"
               and tuple(cut["precursors"]) == group(feed)
               for cut in octk.retrosynthesis(products[0], return_details=True))
    step, = plan(products[0], feed, rule)["steps"].itertuples()
    assert group(*step.coproducts) == group(*products[1:])


@pytest.mark.parametrize("rule,arm,coproducts", [
    (a._THP, "[C@H]3CCC[13CH2]O3", ("O=CCCC[13CH2]O",)),
    (a._BOC, "[13C](=O)OC(C)(C)C", ("O=[13C]=O", "C=C(C)C")),
    (a._PMB, "[13CH2]c3ccc(OC)cc3", ("O[13CH2]c1ccc(OC)cc1",)),
])
def test_labeled_auxiliaries_and_indazole_n2(rule, arm, coproducts):
    feed = f"Fc1ccc2c[15n]({arm})nc2c1"
    goal = "Fc1ccc2c[15nH]nc2c1"
    assert octk.reaction_outcomes(feed, rule)["outcomes"] == [group(goal, *coproducts)]


def test_no_tautomer_stereo_or_isotope_stock_substitution():
    goal = "C[C@H](F)c1cc[15nH]n1"
    feed = "C[C@H](F)c1cc[15n](C2CCCCO2)n1"
    assert plan(goal, feed, a._THP)["found"]
    for wrong in (feed.replace("@", "@@"), feed.replace("@", ""), feed.replace("15", ""),
                  "C[C@H](F)c1cc[15n]n1C1CCCCO1"):
        assert not plan(goal, wrong, a._THP)["found"]


@pytest.mark.parametrize("rule,arm", [
    (a._THP, "C2CCCCO2"), (a._BOC, "C(=O)OC(C)(C)C"), (a._PMB, "Cc2ccc(OC)cc2"),
])
def test_pyrazole_preserves_alkene_geometry_and_drawn_tautomer(rule, arm):
    feed = f"C/C=C/c1ccn({arm})n1"
    result = octk.reaction_outcomes(feed, rule)["outcomes"]
    assert len(result) == 1
    assert Chem.CanonSmiles("C/C=C/c1cc[nH]n1") in result[0]
    assert Chem.CanonSmiles("C/C=C/c1ccn[nH]1") not in result[0]


@pytest.mark.parametrize("rule,feed", [
    (a._THP, "c1ccn(C2CCCCO2)c1"),
    (a._THP, "c1ccn(C2CCCO2)n1"),
    (a._THP, "c1ccn(C2CC(C)CCO2)n1"),
    (a._THP, "CC(C)(C)OC(=O)NCc1ccn(C2CCCCO2)n1"),
    (a._THP, "COC(OC)c1ccn(C2CCCCO2)n1"),
    (a._THP, "C[Si](C)(C)OCc1ccn(C2CCCCO2)n1"),
    (a._THP, "O1CCCCC1n1ncc(-c2ccn(C3CCCCO3)n2)c1"),
    (a._BOC, "CCOC(=O)n1nccc1"),
    (a._BOC, "[13CH3]C(C)(C)OC(=O)n1nccc1"),
    (a._BOC, "CC(C)(C)OC(=O)n1nccc1COC1CCCCO1"),
    (a._BOC, "CC(C)(C)OC(=O)n1nccc1C(=O)OC(C)(C)C"),
    (a._PMB, "COc1cccc(Cn2nccc2)c1"),
    (a._PMB, "CCOc1ccc(Cn2nccc2)cc1"),
    (a._PMB, "COc1ccc(Cn2nccc2C2CO2)cc1"),
    (a._PMB, "COc1ccc(Cn2nccc2COCc2ccc(OC)cc2)cc1"),
])
def test_incompatible_or_wrong_handle(rule, feed):
    assert not octk.reaction_outcomes(feed, rule)["outcomes"]
