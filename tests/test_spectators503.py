"""Distinguish remote acids and intact Boc from closely competing sites."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


FISCHER = "Fischer indole synthesis"
OXIME = "oxime formation with hydroxylamine"
AMMONIA = "ester ammonolysis with explicit ammonia"
OXADIAZOLE = "1,2,4-oxadiazole from amidoxime and acetic anhydride"


def test_prepared_anilide_requires_real_arm_and_retains_its_label():
    from organic_chemistry_toolkit.route_planner import _release_options

    goal = Chem.CanonSmiles("CNc1ccc(F)cc1")
    feed = Chem.CanonSmiles("CC[13C](=O)N(C)c1ccc(F)cc1")
    wrong = Chem.CanonSmiles("CC[13C](=O)N(C)c1cccc(F)c1")
    mol = Chem.MolFromSmiles(goal)
    assert not list(_release_options(goal, mol, {wrong: []}, ()))
    (step,), = _release_options(goal, mol, {feed: [], wrong: []}, ())
    assert step["inputs"] == (feed,) and step["check"] == "exact_match"
    assert step["coproducts"] == ("CC[13C](=O)O",)


def test_tertiary_amide_survives_ring_closure():
    result = octk.reaction_outcomes("CN(C)[13C](=O)CCC(N)=NO", OXADIAZOLE, "CC(=O)OC(C)=O")
    expected = ("CN(C)[13C](=O)CCc1noc(C)n1", "O", "CC(=O)O")
    assert result["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, expected)))]


def test_remote_acid_and_carbonyl_oxygen():
    result = octk.reaction_outcomes("CC(=[18O])c1ccc(C(=O)O)cc1", OXIME, "[15NH2][17OH]")
    assert result["outcomes"] == [("CC(=[15N][17OH])c1ccc(C(=O)O)cc1", "[18OH2]")]
    result = octk.reaction_outcomes("[15NH2]Nc1ccccc1", FISCHER, "[18O]=C1CCC(C(=O)O)CC1")
    assert result["outcomes"] == [tuple(sorted(("[15NH3]", "[18OH2]",
        Chem.CanonSmiles("O=C(O)C1CCc2[nH]c3ccccc3c2C1"))))]


def test_ester_ammonolysis_preserves_boc():
    ester = "COC(=O)CCNC(=O)OC(C)(C)C"
    result = octk.reaction_outcomes(ester, AMMONIA, "[15NH3]")
    assert result["outcomes"] == [("CC(C)(C)OC(=O)NCCC([15NH2])=O", "CO")]


@pytest.mark.parametrize("name,first,second", [
    (OXADIAZOLE, "CNC(=O)CCC(N)=NO", "CC(=O)OC(C)=O"),
    (OXADIAZOLE, "CN(C)C(=O)CC(=O)CC(N)=NO", "CC(=O)OC(C)=O"),
    (FISCHER, "NNc1ccccc1", "CC(=O)CC(=O)O"),
    (FISCHER, "NNc1ccccc1", "CC(=O)C(=O)O"),
    (FISCHER, "NNc1ccccc1", "CC(=O)CCCC(=O)OC"),
    (OXIME, "CC(=O)CCC(=O)O", "NO"),
    (OXIME, "CC(=O)CC(=O)OC", "NO"),
    (OXIME, "CC(=O)CC(C)=O", "NO"),
    (AMMONIA, "COC(=O)CCN", "N"),
    (AMMONIA, "COC(=O)CCNC(=O)OC", "N"),
    (AMMONIA, "COC(=O)CC(N)CNC(=O)OC(C)(C)C", "N"),
])
def test_competing_sites_remain_blocked(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]
