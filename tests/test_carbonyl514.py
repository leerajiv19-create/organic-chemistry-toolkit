import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _carbonyl514 as c


@pytest.mark.parametrize("amine", ["[15NH]CC", "[15N](C)CC", "[15N]1CCCCC1"])
def test_formyl_carbon_is_the_methyl(amine):
    feed = "O=[13CH]" + amine
    goal = Chem.CanonSmiles("[13CH3]" + amine)
    out = octk.reaction_outcomes(feed, c._FORMAMIDE)
    assert out["outcomes"] == [(goal,)]
    assert any(x["forward_reaction"] == c._FORMAMIDE and x["forward_status"] == "exact_match"
               and list(x["precursors"]) == [Chem.CanonSmiles(feed)]
               for x in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["CC(=O)NCC", "O=CN", "O=CNCC#N", "O=CNCC(=O)OC",
                                  "O=CNCC(=O)NC", "O=CNCCBr", "O=CNOC"])
def test_not_an_isolated_alkyl_formamide(feed):
    assert not octk.reaction_outcomes(feed, c._FORMAMIDE)["outcomes"]


@pytest.mark.parametrize("name,chain", tuple(zip(c._IMINES, ("C[C@H](F)C", "CC[C@H](F)C"))))
def test_amino_ketone_closure(name, chain):
    feed = "[15NH2]" + chain + "[13C](=[18O])c1ccccc1"
    goal = Chem.CanonSmiles("[15N]1" + chain + "[13C]=1c1ccccc1")
    out = octk.reaction_outcomes(feed, name)
    assert out["outcomes"] == [tuple(sorted((goal, "[18OH2]")))]
    assert any(x["forward_reaction"] == name and x["forward_status"] == "exact_match"
               and list(x["precursors"]) == [Chem.CanonSmiles(feed.replace("[18O]", "O"))]
               for x in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["NCCC(=O)C", "NCCCCCC(=O)C", "NCCCC(=O)OC",
                                  "CNCCCC(=O)C", "NCCCC(=O)CCC=O", "NCCCC(=O)CN"])
def test_imine_scope(feed):
    assert all(not octk.reaction_outcomes(feed, name)["outcomes"] for name in c._IMINES)
