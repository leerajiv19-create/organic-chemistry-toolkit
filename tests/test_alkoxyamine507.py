import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._aldoxime_ethers import _EXTENDED


@pytest.mark.parametrize("arm", ["CCC", "CCCC", "C(C)C", "C[C@H](F)C", "C1CCCC1"])
def test_longer_alkoxyamine_keeps_the_complete_arm(arm):
    aldehyde = "CSC[C@H](NC(C)=O)C=[17O]"
    donor = "[15NH2][18O]" + arm
    product = Chem.CanonSmiles("CSC[C@H](NC(C)=O)C=[15N][18O]" + arm)
    report = octk.reaction_outcomes(aldehyde, _EXTENDED, donor)
    assert report["outcomes"] == [tuple(sorted((product, "[17OH2]")))]
    assert not report["major_outcomes"]
    assert any(c["forward_reaction"] == _EXTENDED and c["forward_status"] == "exact_match"
               and Chem.CanonSmiles(donor) in c["precursors"]
               for c in octk.retrosynthesis(product, return_details=True))


@pytest.mark.parametrize("feed,donor", [
    ("CC=O", "NO"), ("CC=O", "CON"), ("CC=O", "CCON"), ("CC=O", "CCCNO"),
    ("CC=O", "CCCONC"), ("CC=O", "CC(C)(C)ON"), ("NCCC=O", "CCCON"),
    ("CC(=O)CC=O", "CCCON"), ("O=CCC=O", "CCCON"), ("CC=O", "O=CCCON"),
    ("CS(=O)CC=O", "CCCON"), ("CC=O", "NCCCON"), ("CC=O", "ClCCCON")])
def test_competing_sites_and_partner_identity(feed, donor):
    assert not octk.reaction_outcomes(feed, _EXTENDED, donor)["outcomes"]
