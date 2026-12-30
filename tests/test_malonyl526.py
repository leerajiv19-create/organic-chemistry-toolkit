import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._malonyl526 import _CLOSE


ACID = "O=C(O)CC(=O)O"


@pytest.mark.parametrize("tail", ["C", "c2ccccc2", "C2CCCCC2", "[C@@H](C)CC"])
def test_retained_urea_center(tail):
    urea = "CC[15NH][13C](=[18O])N" + tail
    goal = Chem.CanonSmiles("CC[15N]1[13C](=[18O])N(" + tail + ")C(=O)CC1=O")
    report = octk.reaction_outcomes(urea, _CLOSE, ACID)
    assert report["outcomes"] == [tuple(sorted((goal, "O", "O")))]
    assert any(row["forward_reaction"] == _CLOSE and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (urea, ACID)))
               for row in octk.retrosynthesis(goal, return_details=True))


def test_malonate_ends_are_not_ranked():
    result = octk.reaction_outcomes("CNC(=O)NCC", _CLOSE, "O=[13C]([18OH])[13CH2]C(=O)O")
    assert not result["major_outcomes"]
    assert set(result["outcomes"]) == {tuple(sorted((Chem.CanonSmiles(y), "O", "[18OH2]"))) for y in (
        "CN1C(=O)N(CC)[13C](=O)[13CH2]C1=O", "CN1C(=O)N(CC)C(=O)[13CH2][13C]1=O")}


@pytest.mark.parametrize("feed", [
    "NC(=O)NC", "CN(C)C(=O)NC", "CNC(=S)NC", "CNC(=O)CC", "O=C1NCCN1",
    "NCCNC(=O)NC", "OCCNC(=O)NC", "CC(=O)NC(=O)NC", "CNC(=O)Nc1ccc(S(=O)(=O)Cl)cc1",
])
def test_urea_exclusions(feed):
    assert not octk.reaction_outcomes(feed, _CLOSE, ACID)["outcomes"]


@pytest.mark.parametrize("feed", [
    "O=C(O)C(=O)O", "O=C(O)CCC(=O)O", "COC(=O)CC(=O)OC", "CC(C(=O)O)C(=O)O",
])
def test_wrong_diacid(feed):
    assert not octk.reaction_outcomes("CCNC(=O)NC", _CLOSE, feed)["outcomes"]
