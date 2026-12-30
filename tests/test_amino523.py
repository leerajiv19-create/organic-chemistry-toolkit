import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._explicit_transfers import _BOC_TRANSFER


BOC = "CC(C)(C)OC(=O)"
DONOR = BOC + "OC(=O)OC(C)(C)C"


@pytest.mark.parametrize("tail", [
    "[C@H](Cc1ccccc1O)C(=O)O", "[C@@H](Cc1cccc(O)c1)C(=O)O",
    "[C@H](Cc1ccc(O)cc1)C(=O)O", "1Cc2cccc(O)c2C[C@@H]1C(=O)O",
    "CCCCCCC(=O)O", "CCCCCCCCC(=O)O", "CCCCCCCCCCCCC(=O)O",
])
def test_acid_restored_after_n_capture(tail):
    feed = "N" + tail
    goal = Chem.CanonSmiles(BOC + feed)
    result = octk.reaction_outcomes(feed, _BOC_TRANSFER, DONOR)
    assert result["outcomes"] == [tuple(sorted((goal, "CC(C)(C)O", "O=C=O")))]
    assert not result["major_outcomes"]
    assert any(row["forward_reaction"] == _BOC_TRANSFER and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (feed, DONOR)))
               for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", [
    "NCCCC(=O)O", "NCCc1ccc(O)cc1", "NC(Cc1cc(O)c(O)cc1)C(=O)O",
    "NC(Cc1ccc(O)cc1)C(=O)OC", "NCCCCCC(O)C(=O)O", "NCCCCCC(N)C(=O)O",
])
def test_no_generic_phenol_or_diamine_exemption(feed):
    assert not octk.reaction_outcomes(feed, _BOC_TRANSFER, DONOR)["outcomes"]
