import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


REACTION = "benzylic chloride hydrogenolysis"


@pytest.mark.parametrize("ring", ["c1ccccc1", "c1ccncc1", "c1ccc([C@H](C)CC)cc1", "c1ccc([C@@H](C)CC)cc1"])
@pytest.mark.parametrize("start,end", [("[13CH2]", "[13CH3]"), ("[13C](F)(F)", "[13CH](F)(F)")])
def test_only_benzylic_chloride_replaced(ring, start, end):
    mol = Chem.MolFromSmiles("[37Cl]" + start + ring)
    expected = tuple(sorted(("[37ClH]", Chem.CanonSmiles(end + ring))))
    for source in Chem.MolToRandomSmilesVect(mol, 3, randomSeed=45):
        report = octk.reaction_outcomes(source, REACTION, explain=True)
        assert report["outcomes"] == [expected]
        assert not report["invalid_outcomes"]
        refs = report["ranked_outcomes"][0]["why"]["changes"]["product_origins"]
        assert sorted(ref for group in refs for ref in group) == [(0, i) for i in range(mol.GetNumAtoms())]


@pytest.mark.parametrize("source", [
    "Clc1ccccc1", "ClCCc1ccccc1", "CC(Cl)c1ccccc1", "FC(Cl)c1ccccc1", "ClCc1ccccc1.O",
    "ClCc1ccc(CCl)cc1", "ClCc1ccc(Br)cc1", "ClCc1ccc(OCc2ccccc2)cc1", "ClCc1ccc(C=C)cc1",
    "ClCc1ccc([N+](=O)[O-])cc1", "ClCc1ccc(C#N)cc1", "ClCc1ccc(SC)cc1",
])
def test_no_unsupported_hydrogenolysis_or_assumed_selectivity(source):
    assert not octk.reaction_outcomes(source, REACTION)["outcomes"]


def test_planner_dechlorinates_before_installing_aryl_bromide():
    route = octk.plan_retrosynthesis("Cc1ccc(Br)cc1", ["ClCc1ccccc1"],
                                     max_steps=2, forward_depth=1, carbon_stock=True, stock_only=True,
                                     final_reaction="aromatic bromination", top=1, show=False)
    first, last = route["steps"].itertuples()
    assert first.reaction == REACTION and first.coproducts == ("Cl",)
    assert last.inputs == (first.product,) and last.alternatives == 2
