"""Exhaustive reduction of two esters on a single retained scaffold."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


DIESTER = "LiAlH4 diester reduction"


def _plan(feed, goal, **opts):
    return octk.plan_retrosynthesis(goal, [feed], carbon_stock=True, max_steps=1,
                                    max_nodes=30, forward_depth=1, first_match=True,
                                    show=False, **opts)


@pytest.mark.parametrize("feed,diol,left,right", [
    ("COC(=O)CC(=O)OC", "OCCCO", "CO", "CO"),
    ("CCOC(=O)C1(CCC1)C(=O)OCC", "OCC1(CCC1)CO", "CCO", "CCO"),
    ("[13CH3][18O][13C](=O)CC[C@H](C)CC(=[17O])O[13CH2]C",
     "O[13CH2]CC[C@H](C)CC[17OH]", "[13CH3][18OH]", "C[13CH2]O"),
    ("COC(=[18O])c1cc(F)cc(C(=O)[17O]CC)c1", "[18OH]Cc1cc(F)cc(CO)c1", "CO", "CC[17OH]"),
])
def test_complete_product_tuple_and_exact_stock(feed, diol, left, right):
    expected = tuple(sorted(map(Chem.CanonSmiles, (diol, left, right))))
    mol = Chem.MolFromSmiles(feed)
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert octk.reaction_outcomes(substrate, DIESTER)["outcomes"] == [expected]
    result = _plan(feed, diol)
    assert result["found"]
    step, = result["steps"].itertuples()
    assert step.reaction == DIESTER and step.product == Chem.CanonSmiles(diol)
    assert sorted(step.coproducts) == sorted(map(Chem.CanonSmiles, (left, right)))
    assert {ref[1] for ref in step.route_origins.values()} == {Chem.CanonSmiles(feed)}
    assert not _plan(feed, diol, exclude=[DIESTER])["found"]


@pytest.mark.parametrize("feed", [
    "COC(=O)CC.CCC(=O)OCC", "COC(=O)CCC(=O)OC.C", "CC(=O)OCCOC(=O)C",
    "COC(=O)CCOC(=O)C", "COC(=O)C1CCOC1=O", "COC(=O)CC(=O)O",
    "COC(=O)C(C(=O)OC)C(=O)OC", "COC(=O)CC(C#N)C(=O)OCC",
    "COC(=O)CC(=O)CC(=O)OC", "COC(=O)C(Br)CC(=O)OC",
    "COC(=O)C1OC1C(=O)OC", "COC(=O)C=CC(=O)OC", "COC(=O)C(=O)OC",
])
def test_reject_wrong_connectivity_or_competition(feed):
    assert not octk.reaction_outcomes(feed, DIESTER)["outcomes"]


def test_no_mono_reduction_or_label_exchange():
    feed = "C[18O]C(=O)CCC(=O)OC"
    assert not _plan(feed, "[18OH]CCCCO")["found"]
    assert not _plan(feed, "OCCCC(=O)OC")["found"]
    assert not _step(("COC(=O)CCC(=O)OC",), "LiAlH4 ester reduction", "OCCCC(=O)OC", "test")
