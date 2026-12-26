"""Exact partner replay, local inversion and competing functional groups."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes
from organic_chemistry_toolkit import _couplings445 as routes


SUZUKI, BR_N, BR_RING, I_N, I_RING, ETHER = routes._STEPS
DIARYL = "c1ccc(Nc2ccccc2)cc1"
CARBAZOLE = "c1ccc2[nH]c3ccccc3c2c1"
ACID = "OB(O)c1ccccc1"
PHENOL = "Oc1ccccc1"


def _check(name, left, right, *expected, faces=False):
    result = reaction_outcomes(left, name, right, enumerate_faces=faces)
    assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, expected)))]
    assert not result["major_outcomes"]


@pytest.mark.parametrize("name,left,right,target", [
    (SUZUKI, "Clc1ccncc1", "OB(O)c1ccc(F)cc1", "Fc1ccc(-c2ccncc2)cc1"),
    (BR_N, "Brc1ccc(C)cc1", DIARYL, "Cc1ccc(N(c2ccccc2)c2ccccc2)cc1"),
    (I_N, "Ic1ccccc1", "COc1ccc(Nc2ccccc2)cc1", "COc1ccc(N(c2ccccc2)c2ccccc2)cc1"),
    (BR_RING, "Brc1ccccc1", CARBAZOLE, "c1ccc(-n2c3ccccc3c3ccccc32)cc1"),
    (I_RING, "Ic1ccc(F)cc1", CARBAZOLE, "Fc1ccc(-n2c3ccccc3c3ccccc32)cc1"),
    (ETHER, "Cc1ccc(O)cc1", "C[C@H](O)CC", "C[C@@H](Oc1ccc(C)cc1)CC"),
])
def test_exact_stock_reverse_then_forward(name, left, right, target):
    plan = plan_retrosynthesis(target, [left, right], max_steps=1, forward_depth=0,
                               stock_only=True, carbon_stock=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.reaction == name
    assert {origin[1] for origin in step.route_origins.values()} == {
        Chem.CanonSmiles(left), Chem.CanonSmiles(right)}


def test_labels_on_both_partners_and_formal_acid():
    _check(SUZUKI, "Cl[13c]1ccccc1", "OB(O)[12c]1ccc(C)cc1",
           "Cc1cc[12c](-[13c]2ccccc2)cc1")
    _check(BR_N, "[81Br]c1ccccc1", "c1ccc([15NH]c2ccccc2)cc1",
           "c1ccc([15N](c2ccccc2)c2ccccc2)cc1", "[81BrH]")


@pytest.mark.parametrize("alcohol,ether", [
    ("C[C@H]([17OH])C[C@H](F)C", "C[C@@H]([18O]c1ccccc1)C[C@H](F)C"),
    ("C[C@@H]([17OH])CC", "C[C@H]([18O]c1ccccc1)CC"),
    ("CC[C@H]([17OH])C", "C[C@H]([18O]c1ccccc1)CC"),
    ("CC([17OH])CC", "CC([18O]c1ccccc1)CC"),
    ("CC([17OH])C", "CC([18O]c1ccccc1)C"),
    ("CC[17OH]", "CC[18O]c1ccccc1"),
])
def test_phenolic_oxygen_and_inversion(alcohol, ether):
    _check(ETHER, "[18OH]c1ccccc1", alcohol, ether, "[17OH2]")
    if "@" in alcohol:
        _check(ETHER, "[18OH]c1ccccc1", alcohol, ether, "[17OH2]", faces=True)


@pytest.mark.parametrize("name,left,right", [
    (SUZUKI, "Clc1ccccc1", "COB(OC)c1ccccc1"),
    (SUZUKI, "Clc1ccccc1", "CB(O)O"),
    (SUZUKI, "Clc1ccccc1", "OB(O)c1ccc(B(O)O)cc1"),
    (SUZUKI, "Clc1ccccc1", "OB(O)c1ccc(Cl)cc1"),
    (SUZUKI, "Clc1ccc(Br)cc1", ACID),
    (SUZUKI, "Clc1ccc(Cl)cc1", ACID),
    (SUZUKI, "ClC=C", ACID),
    (BR_N, "Clc1ccccc1", DIARYL),
    (BR_N, "Brc1ccccc1", "CNc1ccccc1"),
    (BR_N, "Brc1ccccc1", "Nc1ccccc1"),
    (BR_N, "Brc1ccccc1", "Oc1ccc(Nc2ccccc2)cc1"),
    (BR_N, "Brc1ccc(I)cc1", DIARYL),
    (BR_N, "Brc1ccc(N)cc1", DIARYL),
    (I_RING, "Ic1ccccc1", "c1ccc2[nH]ccc2c1"),
    (I_RING, "Ic1ccccc1", "Cn1c2ccccc2c2ccccc21"),
    (I_RING, "Ic1ccc(B(O)O)cc1", CARBAZOLE),
    (ETHER, PHENOL, "CC(C)(C)O"),
    (ETHER, PHENOL, "CC(C)(C)CO"),
    (ETHER, PHENOL, "OCCO"),
    (ETHER, PHENOL, "C=CCO"),
    (ETHER, PHENOL, "NCCO"),
    (ETHER, PHENOL, "O=C(O)CO"),
    (ETHER, "Oc1ccc(O)cc1", "CCO"),
    (ETHER, "COc1ccccc1", "CCO"),
    (ETHER, PHENOL, PHENOL),
])
def test_exclusions(name, left, right):
    assert not reaction_outcomes(left, name, right)["outcomes"]
