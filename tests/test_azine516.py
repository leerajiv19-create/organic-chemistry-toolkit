import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._nitrogen469 import _DIAMINE


@pytest.mark.parametrize("chain", ["CC", "C[C@H](F)C", "[13CH3]"])
def test_piperazine_with_secondary_amide(chain):
    electrophile = chain + "NC(=O)c1ccc(Cl)nn1"
    goal = Chem.CanonSmiles(chain + "NC(=O)c1ccc(N2CCNCC2)nn1")
    result = octk.reaction_outcomes(electrophile, _DIAMINE, "C1CNCCN1")
    assert any(goal in group for group in result["outcomes"])


@pytest.mark.parametrize("arm", ["NCC", "N", "C(=O)N", "NS(=O)(=O)C", "C(=O)Cl", "C(=O)NCCBr"])
def test_competing_electrophile_or_free_nh(arm):
    assert not octk.reaction_outcomes("Clc1ccc(" + arm + ")nn1", _DIAMINE, "C1CNCCN1")["outcomes"]
