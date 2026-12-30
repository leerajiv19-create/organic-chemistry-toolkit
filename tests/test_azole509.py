"""Separate C2 activation from other azole positions and track the actual nitrogen."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _azole509 as a
from organic_chemistry_toolkit._advanced_families import _AZINE_AMMONIA


@pytest.mark.parametrize("name,ring,donor,residue", [
    (a._THIAZOLE, "Clc1nccs1", "C[15NH]C", "C[15N](C)"),
    (a._THIAZOLE, "Clc1nc(C(=O)OCC)cs1", "C1COCCN1", "C1COCCN1"),
    (a._BENZIMIDAZOLE, "Clc1nc2ccccc2[nH]1", "C[C@H](F)CN(C)CC", None),
    (a._BENZIMIDAZOLE, "Clc1nc2ccccc2[nH]1", "C[C@H](F)CNC", "C[C@H](F)CN(C)"),
    (a._BENZIMIDAZOLE, "Clc1nc2ccccc2[nH]1", "CC(C)(O)CC1CCNCC1", "CC(C)(O)CC1CCN(CC1)"),
    (_AZINE_AMMONIA, "Clc1cc(C(=O)N(C)CC)ccn1", "[15NH3]", "[15NH2]"),
])
def test_amine_displacement(name, ring, donor, residue):
    result = octk.reaction_outcomes(ring, name, donor)
    if residue is None:
        assert not result["outcomes"]
        return
    goal = Chem.CanonSmiles(residue + ring[2:])
    assert result["outcomes"] == [tuple(sorted((goal, "Cl")))]
    assert not result["major_outcomes"]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (ring, donor)))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed,partner", [
    ("Clc1cncs1", "CNC"), ("Clc1ncc[nH]1", "CNC"), ("Clc1nccs1", "CN"),
    ("Clc1nccs1", "NCCNC"), ("Clc1nccs1", "OCCNC"), ("Clc1nccs1", "CNC(C)C=O"),
    ("Clc1nc2ccccc2[nH]1", "N1CCNCC1"), ("Clc1nc2ccccc2[nH]1", "CNCc1ccc(O)cc1"),
])
def test_no_generic_azole_or_free_nucleophile(feed, partner):
    for name in a._STEPS:
        assert not octk.reaction_outcomes(feed, name, partner)["outcomes"]
