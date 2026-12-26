"""Exact partner and competition controls for aromatic substitutions."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _AZINE_AMMONIA
from organic_chemistry_toolkit._heteroaryl454 import _ALCOHOL, _SULFOXIDE, _AZOLE, _NITRATION
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410 import origins


@pytest.mark.parametrize("name,ring,partner,target", [
    (_ALCOHOL, "Brc1nccnc1", "C[C@H]([18OH])CC", "C[C@H]([18O]c1nccnc1)CC"),
    (_ALCOHOL, "Brc1cnccc1C#N", "CCO", "CCOc1cnccc1C#N"),
    (_SULFOXIDE, "CS(=O)c1ccncc1", "[15NH2]c1ccccc1", "c1ccc([15NH]c2ccncc2)cc1"),
    (_AZOLE, "Cn1nc(Cl)nc1", "N1CCOCC1", "Cn1nc(N2CCOCC2)nc1"),
    (_AZOLE, "CCn1nnnc1Cl", "C[15NH]C", "CCn1nnnc1[15N](C)C"),
    (_NITRATION, "c1ccccc1", "O=[15N+]([O-])O", "O=[15N+]([O-])c1ccccc1"),
    (_AZINE_AMMONIA, "Clc1ncc(C(=O)O)cc1", "[15NH3]", "[15NH2]c1ncc(C(=O)O)cc1"),
])
def test_explicit_origins_and_disconnection(name, ring, partner, target):
    target = Chem.CanonSmiles(target)
    inputs = tuple(map(Chem.CanonSmiles, (ring, partner)))
    step = _step(inputs, name, target, "test")
    assert step and origins.verify(step, inputs, target)
    assert any(x["forward_reaction"] == name and x["forward_status"] == "exact_match"
               and sorted(x["precursors"]) == sorted(inputs)
               for x in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("name,ring,partner", [
    (_ALCOHOL, "Brc1cccnc1", "CCO"), (_ALCOHOL, "Brc1ccccc1", "CCO"),
    (_ALCOHOL, "Brc1ccncc1", "CC(C)(C)O"), (_ALCOHOL, "Brc1ccncc1", "NCCO"),
    (_ALCOHOL, "Brc1ccncc1", "OCCO"), (_ALCOHOL, "Brc1ccnc(Cl)c1", "CCO"),
    (_AZOLE, "Clc1ncc[nH]1", "CNC"), (_AZOLE, "Clc1nnn[nH]1", "CNC"),
    (_AZOLE, "Cn1nc(Cl)nc1", "CN"), (_AZOLE, "Cn1nc(Cl)nc1", "CNCCN"),
    (_SULFOXIDE, "CSc1ccncc1", "Nc1ccccc1"), (_SULFOXIDE, "CS(=O)(=O)c1ccncc1", "Nc1ccccc1"),
    (_SULFOXIDE, "CS(=O)c1cccnc1", "Nc1ccccc1"), (_SULFOXIDE, "CS(=O)c1ccncc1", "CNC"),
    (_NITRATION, "c1ccccc1", "O=[N+]([O-])[O-]"), (_NITRATION, "c1ccccc1", "O=NO"),
    (_NITRATION, "Nc1ccccc1", "O=[N+]([O-])O"), (_NITRATION, "C=Cc1ccccc1", "O=[N+]([O-])O"),
    (_AZINE_AMMONIA, "Clc1ncc(C(=O)OC)cc1", "N"), (_AZINE_AMMONIA, "Clc1ncc(C=O)cc1", "N"),
    (_AZINE_AMMONIA, "Clc1ncc(C(=O)Cl)cc1", "N"), (_AZINE_AMMONIA, "Clc1ncc(C(=O)O)cc1", "[NH4+]"),
])
def test_partner_scope(name, ring, partner):
    assert not octk.reaction_outcomes(ring, name, partner)["outcomes"]


def test_nitric_acid_atom_tracking_and_directing_effect():
    result = octk.reaction_outcomes("Cc1ccccc1", _NITRATION, "O=[15N+]([O-])[18OH]")
    assert len(result["outcomes"]) == 3
    assert all("[18OH2]" in group for group in result["outcomes"])
    assert {group[0] for group in result["major_outcomes"]} == {
        "Cc1ccc([15N+](=O)[O-])cc1", "Cc1ccccc1[15N+](=O)[O-]"}


def test_competing_bromoazine_positions():
    result = octk.reaction_outcomes("Brc1cc(Br)ccn1", _ALCOHOL, "CO")
    assert len(result["outcomes"]) == 2 and not result["major_outcomes"]
