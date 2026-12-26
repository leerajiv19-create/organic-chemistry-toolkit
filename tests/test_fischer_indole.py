from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


FISCHER = "Fischer indole synthesis"
PHENYL = "NNc1ccccc1"


def _plan(target, *stock):
    return octk.plan_retrosynthesis(target, list(stock), max_steps=1, forward_depth=0,
                                   stock_only=True, carbon_stock=True, show=False)


@pytest.mark.parametrize("hydrazine,ketone,target", [
    (PHENYL, "O=C1CCc2ccccc21", "c1ccc2[nH]c3c(c2c1)Cc1ccccc1-3"),
    (PHENYL, "O=C1CCCc2ccccc21", "c1ccc2[nH]c3c(c2c1)CCc1ccccc1-3"),
    ("NNc1ccc(OC)cc1", "O=C1CCCCC1", "COc1ccc2[nH]c3c(c2c1)CCCC3"),
    ("NNc1ccccc1Cl", "CC(=O)c1ccccc1", "Clc1cccc2cc(-c3ccccc3)[nH]c12"),
    ("N[15NH]c1ccccc1", "[13CH3][13C](=O)c1ccccc1",
     "c1ccc2[15nH][13c](-c3ccccc3)[13cH]c2c1"),
    (PHENYL, "C[C@H](F)Cc1ccc(C(C)=O)cc1", "C[C@H](F)Cc1ccc(-c2cc3ccccc3[nH]2)cc1"),
])
def test_exact_cut_replays_with_all_carbons(hydrazine, ketone, target):
    step, = _plan(target, hydrazine, ketone)["steps"].itertuples()
    assert step.reaction == FISCHER
    assert step.forward_product == Chem.CanonSmiles(target)
    assert sorted(step.coproducts) == ["N", "O"]
    assert Counter(s for _, s, _ in step.route_origins.values()) == {
        Chem.CanonSmiles(s): sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(s).GetAtoms())
        for s in (hydrazine, ketone)
    }


def test_distinct_alpha_and_ortho_choices_are_unranked():
    result = octk.reaction_outcomes("NNc1cccc(F)c1", FISCHER, "CCC(=O)C")
    assert set(result["outcomes"]) == {
        tuple(sorted((Chem.CanonSmiles(left + right), "N", "O")))
        for left in ("CCc1c", "Cc1c(C)")
        for right in ("c2c(F)cccc2[nH]1", "c2ccc(F)cc2[nH]1")
    }
    assert not result["major_outcomes"]
    assert all(row["label"] == "unranked" for row in result["ranked_outcomes"])


def test_labelled_coproducts_and_ring_atoms():
    result = octk.reaction_outcomes("[15NH2]Nc1ccccc1", FISCHER, "C[13CH2]C(=[18O])c1ccccc1")
    outcome, = result["outcomes"]
    assert set(outcome) == {
        Chem.CanonSmiles("C[13c]1c(-c2ccccc2)[nH]c2ccccc12"), "[15NH3]", "[18OH2]",
    }


def test_only_free_ortho_site_closes_and_carbonyl_becomes_c2():
    result = octk.reaction_outcomes("NNc1[13cH]cccc1Cl", FISCHER, "C[13C](=O)c1ccccc1")
    outcome, = result["outcomes"]
    assert set(outcome) == {
        Chem.CanonSmiles("Clc1ccc[13c]2c[13c](-c3ccccc3)[nH]c12"), "N", "O",
    }


@pytest.mark.parametrize("hydrazine,ketone", [
    ("NNc1c(C)cccc1C", "CC(C)=O"), ("NNc1ccccn1", "CC(C)=O"),
    ("CNNc1ccccc1", "CC(C)=O"), ("N[NH2+]c1ccccc1", "CC(C)=O"),
    (PHENYL + ".C", "CC(C)=O"), (PHENYL, "CCC=O"), (PHENYL, "CC(=O)OC"),
    (PHENYL, "O=C(c1ccccc1)c1ccccc1"), (PHENYL, "CC(C)C(=O)c1ccccc1"),
    (PHENYL, "CC(=O)CC(C)=O"), (PHENYL, "O=C1CCC1"), (PHENYL, "C=CC(C)=O"),
])
def test_scope(hydrazine, ketone):
    assert not octk.reaction_outcomes(hydrazine, FISCHER, ketone)["outcomes"]


@pytest.mark.parametrize("stock", [
    (PHENYL,), (PHENYL, "CC(=O)c1ccccc1"), ("NNc1ccc(F)cc1", "CC(C)=O"),
    ("N[15NH]c1ccccc1", "CC(C)=O"), (PHENYL, "C[13C](C)=O"),
])
def test_incomplete_or_wrong_stock(stock):
    assert not _plan("Cc1cc2ccccc2[nH]1", *stock)["found"]
