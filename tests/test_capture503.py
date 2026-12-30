"""Probe oxygen destinations and exact partner identities independently."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _capture503 as c


def plan(goal, inputs, name):
    return octk.plan_retrosynthesis(goal, inputs, max_steps=1, stock_only=True,
        carbon_stock=True, forward_depth=0, final_reaction=name, first_match=True,
        strict_stereo=True, review_competition=True, show=False)


@pytest.mark.parametrize("name,x,hx", [(c._OXAZOLES[0], "[37Cl]", "[37ClH]"),
                                       (c._OXAZOLES[1], "[81Br]", "[81BrH]")])
def test_oxazole_retained_amide_oxygen(name, x, hx):
    feeds = ("C[13C](=[17O])C" + x, "CC[C@H](C)C(=[18O])[15NH2]")
    goal = "CC[C@H](C)c1[15n][13c](C)c[18o]1"
    step, = plan(goal, feeds, name)["steps"].itertuples()
    assert step.product == Chem.CanonSmiles(goal)
    assert step.inputs == tuple(map(Chem.CanonSmiles, feeds))
    assert set(step.coproducts) == {hx, "[17OH2]"}
    assert not plan(goal, [feeds[0], feeds[1].replace("@", "@@")], name)["found"]


def test_carbamate_oxygen_and_spatial_retention():
    feeds = ("[17O]=[13C]=[15N]c1ccccc1", "C[C@H]([18OH])CC")
    goal = "C[C@H]([18O][13C](=[17O])[15NH]c1ccccc1)CC"
    step, = plan(goal, feeds, c._CARBAMATE)["steps"].itertuples()
    assert step.product == Chem.CanonSmiles(goal)
    assert not step.coproducts
    assert not plan(goal, [feeds[0], "C[C@@H]([18OH])CC"], c._CARBAMATE)["found"]


def test_thiophene_both_sites():
    feeds = ("c1ccsc1", "CN(C)[13CH]=O")
    goals = ("[13CH](=O)c1cccs1", "[13CH](=O)c1ccsc1")
    for goal in goals:
        step, = plan(goal, feeds, c._THIOPHENE)["steps"].itertuples()
        assert step.product == Chem.CanonSmiles(goal) and step.coproducts == ("CNC",)
        assert len(step.other_products) == 1 and step.selectivity == "unranked"


@pytest.mark.parametrize("name,left,right", [
    (c._THIOPHENE, "c1ccsc1", "CN(C)C=[18O]"), (c._THIOPHENE, "c1ccoc1", "CN(C)C=O"),
    (c._THIOPHENE, "Nc1cccs1", "CN(C)C=O"), (c._THIOPHENE, "O=Cc1cccs1", "CN(C)C=O"),
    (c._CARBAMATE, "CCN=C=O", "NCCO"), (c._CARBAMATE, "CCN=C=O", "OCCO"),
    (c._CARBAMATE, "CCN=C=O", "CC(C)(C)O"), (c._CARBAMATE, "O=C=NCCN=C=O", "CO"),
    (c._OXAZOLES[1], "CC(=O)CBr", "CC(=O)NC"), (c._OXAZOLES[1], "CC(=O)CBr", "NCC(N)=O"),
    (c._OXAZOLES[1], "CC(=O)C(C)Br", "CC(N)=O"), (c._OXAZOLES[1], "COC(=O)CBr", "CC(N)=O"),
    (c._OXAZOLES[1], "CNC(=O)CBr", "CC(N)=O"), (c._OXAZOLES[1], "BrCC=O", "CC(N)=O"),
])
def test_competitors_and_scope(name, left, right):
    assert not octk.reaction_outcomes(left, name, right)["outcomes"]
