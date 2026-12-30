"""Independent SNAr controls: activation, atom origins and exact inventory."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _substitution479 as rules


def _plan(target, feeds):
    return octk.plan_retrosynthesis(target, feeds, max_steps=1, stock_only=True,
                                    carbon_stock=True, show=False)


@pytest.mark.parametrize("name,feeds,target,wrong", [
    (rules._FORMYL, ["O=[13CH]c1ccccc1F", "[15NH]1CCCC1"],
     "O=[13CH]c1ccccc1[15N]1CCCC1", "N1CCCC1"),
    (rules._BENZOXAZOLE, ["Clc1nc2ccc(Br)cc2o1", "C[15NH]CC"],
     "CC[15N](C)c1nc2ccc(Br)cc2o1", "C[15NH]C"),
    (rules._FIVE, ["C[C@H]([18OH])Cc1cccnc1Cl"],
     "C[C@@H]1[18O]c2ncccc2C1", "C[C@@H]([18OH])Cc1cccnc1Cl"),
    (rules._SIX, ["[18OH]CCN(C)c1cnccc1Cl"],
     "[18O]1CCN(C)c2cnccc21", "OCCN(C)c1cnccc1Cl"),
])
def test_exact_inventory(name, feeds, target, wrong):
    goal = Chem.CanonSmiles(target)
    assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
               and Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(goal, return_details=True))
    step, = _plan(goal, feeds)["steps"].itertuples()
    assert step.reaction == name
    assert {origin[1] for origin in step.route_origins.values()} == set(map(Chem.CanonSmiles, feeds))
    assert not _plan(goal, [*feeds[:-1], wrong])["found"]


@pytest.mark.parametrize("entry", list(rules._families()), ids=lambda row: row[0])
def test_examples_conserve_all_heavy_atoms(entry):
    name, _, _, _, feeds, products = entry
    result = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    row, = result["ranked_outcomes"]
    assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, products))
    origins = row["why"]["changes"]["product_origins"]
    assert Counter(ref for group in origins for ref in group) == Counter(
        (slot, atom.GetIdx()) for slot, feed in enumerate(feeds)
        for atom in Chem.MolFromSmiles(feed).GetAtoms())


def test_two_activated_fluorides_are_alternatives():
    feeds = ["O=Cc1c(F)cc(F)cc1", "CNC"]
    candidates = ["O=Cc1c(N(C)C)cc(F)cc1", "O=Cc1c(F)cc(N(C)C)cc1"]
    result = octk.reaction_outcomes(feeds[0], rules._FORMYL, feeds[1])
    assert sorted(map(sorted, result["outcomes"])) == sorted(
        sorted((Chem.CanonSmiles(p), "F")) for p in candidates)
    step, = _plan(candidates[0], feeds)["steps"].itertuples()
    assert step.selectivity == "unranked"
    assert len(step.other_products) == 1


def test_protected_second_amine_is_retained():
    result = octk.reaction_outcomes("O=Cc1ccc(F)cc1", rules._FORMYL,
                                    "CC(C)(C)OC(=O)N1CCNCC1")
    products, = result["outcomes"]
    assert set(products) == {"F", Chem.CanonSmiles("CC(C)(C)OC(=O)N1CCN(c2ccc(C=O)cc2)CC1")}


@pytest.mark.parametrize("name,feeds", [
    (rules._FORMYL, ["O=Cc1cccc(F)c1", "CNC"]),
    (rules._FORMYL, ["O=CCc1ccc(F)cc1", "CNC"]),
    (rules._FORMYL, ["O=Cc1ccc(F)cc1", "CN"]),
    (rules._FORMYL, ["O=Cc1ccc(F)cc1", "CN(C)C"]),
    (rules._FORMYL, ["O=Cc1ccc(F)cc1", "CNCCO"]),
    (rules._FORMYL, ["O=Cc1ccc(F)cc1", "N1CCNCC1"]),
    (rules._BENZOXAZOLE, ["Clc1ccc2ocnc2c1", "CNC"]),
    (rules._BENZOXAZOLE, ["Clc1nc2ccccc2s1", "CNC"]),
    (rules._BENZOXAZOLE, ["Clc1nc2ccccc2o1", "CC(=O)NC"]),
    (rules._BENZOXAZOLE, ["Clc1nc2ccccc2o1", "C[NH2+]C"]),
    (rules._FIVE, ["OCCc1ccncc1Cl"]),
    (rules._FIVE, ["OCc1cccnc1Cl"]),
    (rules._SIX, ["OCCOc1ccccc1Cl"]),
    (rules._SIX, ["OCCOc1cc(Cl)cnc1Cl"]),
    (rules._SIX, ["OCCOc1cc(N)cnc1Cl"]),
    (rules._SIX, ["OCC(O)Cc1cccnc1Cl"]),
])
def test_outside_scope(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]
