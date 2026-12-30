import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _carbonyl514 as c


@pytest.mark.parametrize("rule,x", tuple(zip(c._FURANS, ("Cl", "Br"))))
def test_salicylic_aldehyde_oxygen_sources(rule, x):
    first = "[17OH]c1ccccc1[13CH]=[18O]"
    second = "C[C](=O)[13CH2]" + x
    goal = Chem.CanonSmiles("CC(=O)[13c]1[13cH]c2ccccc2[17o]1")
    result = octk.reaction_outcomes(first, rule, second)
    assert result["outcomes"] == [tuple(sorted((goal, "[18OH2]", x)))]
    assert any(row["forward_reaction"] == rule and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == set(map(Chem.CanonSmiles, (first.replace("[18O]", "O"), second)))
               for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("first,second", [
    ("Oc1ccc(C=O)cc1", "CC(=O)CCl"), ("Oc1ccccc1C=O", "COC(=O)CCl"),
    ("Oc1ccccc1C=O", "CC(=O)C(Cl)C"), ("Oc1ccccc1C=O", "ClCC(=O)CCl"),
    ("Oc1cc(N)ccc1C=O", "CC(=O)CCl"), ("Oc1ccccc1C=O", "ClCC=O"),
])
def test_requires_ortho_pair_and_primary_haloketone(first, second):
    assert not octk.reaction_outcomes(first, c._FURANS[0], second)["outcomes"]
