"""A carboxylate dianion is outside the ordinary aldol template."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


@pytest.mark.parametrize("donor,acceptor", [
    ("CC(=O)O", "CCC=O"), ("CC(=O)[O-]", "CCC=O"),
    ("CC=O", "CCC(=O)O"), ("CC=O", "CCC(=O)OC"), ("CC=O", "CCC(N)=O"),
])
def test_ordinary_aldol_rejects_unsupported_roles(donor, acceptor):
    assert not octk.reaction_outcomes(donor, "aldol addition", acceptor)["outcomes"]


def test_ester_enolate_donates_to_aldehyde_not_ester():
    report = octk.reaction_outcomes("COC(C)=O", "aldol addition", "O=CCC(=O)OC")
    assert report["outcomes"] == [(Chem.CanonSmiles("COC(=O)CC(O)CC(=O)OC"),)]
