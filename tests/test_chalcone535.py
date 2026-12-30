import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._chalcone535 import _CONDENSE


def test_oxygen_fates_and_carbon_origin():
    ketone = "[13CH3]C(=[18O])c1ccccc1"
    aldehyde = "[17O]=[13CH]c1ccncc1"
    target = "[18O]=C([13CH]=[13CH]c1ccncc1)c1ccccc1"
    result = octk.reaction_outcomes(ketone, _CONDENSE, aldehyde)
    assert result["outcomes"] == [tuple(sorted((Chem.CanonSmiles(target), "[17OH2]")))]
    assert not result["major_outcomes"]
    plan = octk.plan_retrosynthesis(target, [ketone, aldehyde], stock_only=True,
        max_steps=1, first_match=True, carbon_stock=True, show=False)
    assert plan["found"] and plan["steps"].iloc[0].reaction == _CONDENSE
    assert plan["steps"].iloc[0].coproducts == ("[17OH2]",)


@pytest.mark.parametrize("goal", ["O=C(C=Cc1ccccc1)c1ccccc1", "O=C(C=Cc1ccco1)c1ccccc1"])
def test_reverse_restores_aldehyde(goal):
    assert any(c["forward_reaction"] == _CONDENSE and c["forward_status"] == "exact_match"
               and "CC(=O)c1ccccc1" in c["precursors"]
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("bond", ["/", "\\"])
def test_unspecified_does_not_prove_geometry(bond):
    plan = octk.plan_retrosynthesis("O=C(/C=C" + bond + "c1ccccc1)c1ccccc1",
        ["CC(=O)c1ccccc1", "O=Cc1ccccc1"], final_reaction=_CONDENSE,
        strict_stereo=True, max_steps=1, stock_only=True, show=False)
    assert not plan["found"]


@pytest.mark.parametrize("feed", ["CCC=O", "CC=O", "O=Cc1ccc(C=O)cc1", "O=Cc1ccc(CN)cc1",
                                  "O=Cc1ccccc1CCl", "O=Cc1ccc(C(C)=O)cc1", "O=Cc1ccc(S)cc1"])
def test_acceptor_scope(feed):
    assert not octk.reaction_outcomes("CC(=O)c1ccccc1", _CONDENSE, feed)["outcomes"]


@pytest.mark.parametrize("feed", ["CCC(=O)c1ccccc1", "CC(C)=O", "CC(=O)Oc1ccccc1",
                                  "CC(=O)c1ccc(C(C)=O)cc1"])
def test_donor_scope(feed):
    assert not octk.reaction_outcomes(feed, _CONDENSE, "O=Cc1ccccc1")["outcomes"]
