import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _amic514 as a


def test_only_primary_capture_can_close():
    partner = "O=C1[18O]C(=O)c2ccccc21"
    diamine = "[15NH2]CCCNCC"
    primary = Chem.CanonSmiles("O=C([18OH])c1ccccc1C(=O)[15NH]CCCNCC")
    secondary = Chem.CanonSmiles("O=C([18OH])c1ccccc1C(=O)N(CC)CCC[15NH2]")
    out = octk.reaction_outcomes(partner, a._OPEN, diamine)
    assert set(out["outcomes"]) == {(primary,), (secondary,)}
    assert not out["major_outcomes"]
    for product in (primary, secondary):
        assert any(row["forward_reaction"] == a._OPEN and row["forward_status"] == "exact_match"
                   and set(row["precursors"]) == set(map(Chem.CanonSmiles, (partner, diamine)))
                   for row in octk.retrosynthesis(product, return_details=True))
    goal = Chem.CanonSmiles("CCNCCC[15N]1C(=O)c2ccccc2C1=O")
    assert octk.reaction_outcomes(primary, a._CLOSE)["outcomes"] == [tuple(sorted((goal, "[18OH2]")))]
    assert not octk.reaction_outcomes(secondary, a._CLOSE)["outcomes"]


@pytest.mark.parametrize("feed", ["NCCN", "CNCCNC", "CNCCNCCN", "NCCO", "CNCCNCCO"])
def test_diamine_scope(feed):
    assert not octk.reaction_outcomes("O=C1OC(=O)c2ccccc21", a._OPEN, feed)["outcomes"]


@pytest.mark.parametrize("feed", ["CNC(=O)c1cccc(C(=O)O)c1", "CN(C)C(=O)c1ccccc1C(=O)O",
                                  "CNC(=O)c1ccccc1C(=O)OC", "CNC(=O)CCC(=O)O"])
def test_requires_ortho_amic_acid(feed):
    assert not octk.reaction_outcomes(feed, a._CLOSE)["outcomes"]
