import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aldoxime_ethers as e


@pytest.mark.parametrize("i,tail", [(0, "C"), (1, "CC")])
@pytest.mark.parametrize("ring", ["O=C(O)c1ccc(cc1)", "CS(=O)(=O)c1ccc(cc1)"])
def test_capture_only(i, tail, ring):
    donor = "[15NH2][18O]" + tail
    oxime = Chem.CanonSmiles(ring + "C=[15N][18O]" + tail)
    out = octk.reaction_outcomes(ring + "C=[17O]", e._CAPTURE[i], donor)
    assert out["outcomes"] == [tuple(sorted((oxime, "[17OH2]")))]
    assert not octk.reaction_outcomes(oxime, e._REDUCE[i])["outcomes"]


@pytest.mark.parametrize("feed", ["O=Cc1ccccc1C(=O)O", "O=CCCC(=O)O", "O=CCS(=O)C",
                                  "O=CCS(=O)(=O)Cl", "O=Cc1ccc(C(=O)OC)cc1", "O=CCC(C)=O"])
def test_competition(feed):
    assert not octk.reaction_outcomes(feed, e._CAPTURE[0], "CON")["outcomes"]
