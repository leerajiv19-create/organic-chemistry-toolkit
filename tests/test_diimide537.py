import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._diimide537 import _REDUCE
from organic_chemistry_toolkit._allyl_phenols import _CLAISEN


def test_labels_and_remote_stereo():
    feed = "[13CH2]=[13CH]C[C@H](F)c1ccc(C=O)cc1"
    target = "[13CH3][13CH2]C[C@H](F)c1ccc(C=O)cc1"
    assert octk.reaction_outcomes(feed, _REDUCE)["outcomes"] == [(Chem.CanonSmiles(target),)]
    assert any(c["forward_reaction"] == _REDUCE and c["forward_status"] == "exact_match"
               and c["precursors"] == (Chem.CanonSmiles(feed),)
               for c in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("feed", ["C=CC=C", "C=CCC=C", "C=CCC#C", "C=CC=O", "C=Cc1ccccc1",
                                  "C=CCOC(C)(C)C", "C=CCC1CO1", "C=CCC(OC)OC", "C=C(C)C", "CC=CC"])
def test_unsuitable_substrates(feed):
    assert not octk.reaction_outcomes(feed, _REDUCE)["outcomes"]


def test_rearrangement_precedes_reduction():
    target = "CCCc1cc(F)cc(C=O)c1O"
    feed = "C=CCOc1ccc(F)cc1C=O"
    def plan(steps, exclude=()):
        return octk.plan_retrosynthesis(target, [feed], max_steps=steps, max_nodes=30,
            first_match=True, carbon_stock=True, stock_only=True, final_reaction=_REDUCE,
            exclude=exclude, show=False)
    route = plan(2)
    assert tuple(route["steps"].reaction) == (_CLAISEN, _REDUCE)
    assert not plan(1)["found"]
    assert not plan(2, [_CLAISEN])["found"]
