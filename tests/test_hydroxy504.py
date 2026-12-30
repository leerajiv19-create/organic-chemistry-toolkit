"""Account for each redox step and the carbon from the supplied acid."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


FEED = "CC(=O)CCC[13C](=O)O"
AMINE = "C1COCCN1"
TARGET = "CC(=O)CCC[13CH2]N1CCOCC1"
ORDER = ("NaBH4 ketone reduction", "amide formation", "LiAlH4 amide reduction",
         "PCC secondary alcohol oxidation")


def plan(**overrides):
    limits = dict(max_steps=4, max_nodes=8, forward_depth=1, first_match=True,
                  review_competition=True, stock_only=True, strict_stereo=True,
                  carbon_stock=True, show=False)
    return octk.plan_retrosynthesis(TARGET, [FEED, AMINE], **(limits | overrides))


@pytest.mark.parametrize("trace", [False, True])
def test_restore_carbonyl_after_reduction(trace):
    result = plan(carbon_stock=trace)
    steps = list(result["steps"].itertuples())
    assert tuple(s.reaction for s in steps) == ORDER
    assert all(s.check == "exact_match" for s in steps)
    assert steps[-1].product == Chem.CanonSmiles(TARGET)
    mol = Chem.MolFromSmiles(steps[-1].product)
    carbon, = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsotope() == 13]
    kind, feed, index = steps[-1].route_origins[carbon]
    assert kind == "starting material" and feed == Chem.CanonSmiles(FEED)
    assert Chem.MolFromSmiles(feed).GetAtomWithIdx(index).GetIsotope() == 13


@pytest.mark.parametrize("limits", [dict(max_steps=3), *(dict(exclude=[name]) for name in ORDER)])
def test_no_implicit_redox_or_coupling(limits):
    assert not plan(**limits)["found"]
