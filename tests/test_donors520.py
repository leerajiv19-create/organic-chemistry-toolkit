import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._benzylic479 import _APPEL
from organic_chemistry_toolkit._peracid489 import _FIRST, _SECOND


@pytest.mark.parametrize("arm", ["Cc1nccs1", "CCOS(=O)(=O)C", "CCOS(=O)(=O)c1ccccc1"])
def test_only_thioether_oxidized(arm):
    feed = "CSc2ccc(" + arm + ")cc2"
    goal = Chem.CanonSmiles(feed.replace("CS", "CS(=[18O])"))
    donor = "CCC(=O)[17O][18OH]"
    report = octk.reaction_outcomes(feed, _FIRST, donor)
    assert report["outcomes"] == [tuple(sorted((goal, "CCC(=O)[17OH]")))]
    assert not report["major_outcomes"]
    assert not octk.reaction_outcomes(goal, _SECOND, donor)["outcomes"]


@pytest.mark.parametrize("feed", ["CSCCSC", "CSCc1cccs1", "CSCCS(=O)C", "CSCCS(=O)(=O)Cl",
                                  "CSCCN", "CSCC(=O)C", "CCOS(=O)(=O)C", "CCc1nccs1"])
def test_unresolved_peracid_competition(feed):
    assert not octk.reaction_outcomes(feed, _FIRST, "CC(=O)OO")["outcomes"]


@pytest.mark.parametrize("arm", ["c1oc2ccccc2c1", "CCCCn1cnc2ccccc21",
                                 "COCC(=O)N[C@H]1CCN(C(=O)OC(C)(C)C)C1"])
def test_appel_with_spectator(arm):
    feed = "[18OH]C" + arm
    expected = (Chem.CanonSmiles("BrC" + arm), "Br[13CH](Br)Br",
                "[18O]=P(c1ccccc1)(c1ccccc1)c1ccccc1")
    report = octk.reaction_outcomes(feed, _APPEL, "Br[13C](Br)(Br)Br")
    assert report["outcomes"] == [tuple(sorted(expected))]


@pytest.mark.parametrize("feed", ["OCCNC(=O)C", "OCCOC(=O)NC", "OCCN", "OCCCSc1ccccc1",
                                  "OCCc1ccco1", "OCCc1ccccn1", "OCCn1cnc2ccccc21",
                                  "OCCCn1cnc2ccccc21", "OCCc1nc2ccccc2[nH]1"])
def test_appel_competition(feed):
    assert not octk.reaction_outcomes(feed, _APPEL, "BrC(Br)(Br)Br")["outcomes"]
