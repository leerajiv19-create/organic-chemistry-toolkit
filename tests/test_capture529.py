import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._sulfonylurea529 import _CAPTURE


DONOR = "O=C=NS(=O)(=O)c1ccccc1"


@pytest.mark.parametrize("ring", ["c1ncccn1", "c1nc(OC)nc(OC)n1", "c1nc(C)cc(OC)n1"])
def test_two_distinct_nitrogens_and_retained_carbonyl(ring):
    amine = "[15NH2]" + ring
    donor = "[18O]=[13C]=NS(=O)(=O)c1ccc([C@H](C)CC)cc1"
    goal = Chem.CanonSmiles("[18O]=[13C]([15NH]" + ring + ")NS(=O)(=O)c1ccc([C@H](C)CC)cc1")
    result = octk.reaction_outcomes(amine, _CAPTURE, donor)
    assert result["outcomes"] == [(goal,)]
    assert any(row["forward_reaction"] == _CAPTURE and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (amine, donor)))
               for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("amine", [
    "Nc1ccccc1", "Nc1ccccn1", "Nc1ccncn1", "CNc1ncccn1", "Nc1nc(N)ccn1",
    "Nc1nc(O)ccn1", "Nc1nc(CCl)ccn1", "Nc1nc(C=O)ccn1", "[NH3+]c1ncccn1",
])
def test_wrong_or_competing_amino_site(amine):
    assert not octk.reaction_outcomes(amine, _CAPTURE, DONOR)["outcomes"]


@pytest.mark.parametrize("donor", [
    "O=C=Nc1ccccc1", "O=C=NS(=O)(=O)Cl", "CS(=O)(=O)N=C=O",
    "S=C=NS(=O)(=O)c1ccccc1", DONOR + "N", DONOR + "O", DONOR + "N=C=O",
])
def test_wrong_or_competing_donor(donor):
    assert not octk.reaction_outcomes("Nc1ncccn1", _CAPTURE, donor)["outcomes"]
