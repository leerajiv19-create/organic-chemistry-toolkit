import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._azine_routes import _FLUORO_ETHER
from organic_chemistry_toolkit._advanced_families import _ARYL_ALCOHOL


@pytest.mark.parametrize("group", ["S(=O)(=O)C", "S(=O)(=O)c2ccccc2", "C(=O)OC(C)(C)C"])
def test_phenoxide_positions(group):
    source = "Fc1cc(F)ccc1" + group
    donor = "Clc1ccc([18OH])cc1"
    paths = octk.reaction_outcomes(source, _FLUORO_ETHER, donor)
    assert not paths["major_outcomes"]
    goals = [Chem.CanonSmiles(x + group) for x in (
        "Clc1ccc(cc1)[18O]c1cc(F)ccc1",
        "Fc1cc([18O]c2ccc(Cl)cc2)ccc1")]
    assert set(paths["outcomes"]) == {tuple(sorted((y, "F"))) for y in goals}
    for goal in goals:
        assert any(row["forward_reaction"] == _FLUORO_ETHER and row["forward_status"] == "exact_match"
                   and set(row["precursors"]) == set(map(Chem.CanonSmiles, (source, donor)))
                   for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("electrophile", [
    "Fc1cccc(S(=O)(=O)C)c1", "Fc1ccc(CS(=O)(=O)C)cc1", "Fc1ccc(OS(=O)(=O)C)cc1",
    "Fc1ccc(S(=O)C)cc1", "Fc1ccc(OC(C)=O)cc1", "Fc1ccc(C(=O)O)cc1",
    "Fc1ccc(S(=O)(=O)Cl)cc1", "Fc1ccc(C(=O)OCC)c(Cl)c1",
])
def test_phenol_exclusions(electrophile):
    assert not octk.reaction_outcomes(electrophile, _FLUORO_ETHER, "Oc1ccccc1")["outcomes"]


@pytest.mark.parametrize("tail", ["NC", "Nc2ccccc2", "N(C)C"])
def test_alkoxide_sulfonamide(tail):
    source = "Fc1ccc(S(=O)(=O)" + tail + ")cc1"
    result = octk.reaction_outcomes(source, _ARYL_ALCOHOL, "C[C@H]([18OH])CC")
    assert result["outcomes"] == [(Chem.CanonSmiles("C[C@H]([18O]" + source[1:] + ")CC"),)]
    assert not result["major_outcomes"]


@pytest.mark.parametrize("source", [
    "Fc1cccc(S(=O)(=O)NC)c1", "Fc1ccc(CS(=O)(=O)NC)cc1", "Fc1ccc(S(=O)(=O)Cl)cc1",
    "Fc1ccc(S(=O)(=O)NC)c(Cl)c1", "Fc1ccc(S(=O)(=O)NCCN)cc1",
])
def test_alkoxide_controls(source):
    assert not octk.reaction_outcomes(source, _ARYL_ALCOHOL, "COCCO")["outcomes"]
