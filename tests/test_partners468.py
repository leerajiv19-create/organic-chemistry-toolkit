"""Exact partner identity, transfer scope and conditional site selection."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners468 as t


@pytest.mark.parametrize("name,feeds,products", [
    (t._ALKYL, ("N#C[13CH2]c1ccc(F)cc1", "BrC1CCCCC1"),
     ("N#C[13CH](c1ccc(F)cc1)C1CCCCC1", "Br")),
    (t._ALKYL, ("COc1ccccc1CC#N", "BrC1CCOCC1"),
     ("COc1ccccc1C(C#N)C1CCOCC1", "Br")),
    (t._HYDRATE, ("[15N]#[13C]C(c1ccccc1)C1CCCC1", "[18OH2]"),
     ("[15NH2][13C](=[18O])C(c1ccccc1)C1CCCC1",)),
    (t._HYDRATE, ("N#Cc1ccc([C@H](C)F)cc1", "O"), ("NC(=O)c1ccc([C@H](C)F)cc1",)),
    (t._SULFONYL, ("CCS(=O)(=O)Cl", "CNc1ccc(N2CCNCC2)cc1"),
     ("CNc1ccc(N2CCN(S(=O)(=O)CC)CC2)cc1", "Cl")),
    (t._SULFONYL, ("ClS(=O)(=O)c1ccc(F)cc1", "Nc1cccc([C@H]2CCNC2)c1"),
     ("Nc1cccc([C@H]2CCN(S(=O)(=O)c3ccc(F)cc3)C2)c1", "Cl")),
])
def test_exact_partner_replay(name, feeds, products):
    report = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)
    assert not report["blocked"] and not report["invalid_outcomes"]
    assert list(map(Counter, report["outcomes"])) == [Counter(map(Chem.CanonSmiles, products))]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and Counter(c["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_ring_site_unassigned_remote_center_preserved(tag):
    report = octk.reaction_outcomes("N#CCc1ccccc1", t._ALKYL, f"Br[C{tag}H]1C[C@H](C)CCC1")
    expected = Chem.CanonSmiles("N#CC(c1ccccc1)C1C[C@H](C)CCC1")
    assert list(map(Counter, report["outcomes"])) == [Counter([expected, "Br"])]


@pytest.mark.parametrize("name,first,second", [
    (t._ALKYL, "N#CCc1ccccc1", "CC(C)Br"),
    (t._ALKYL, "N#CCc1ccccc1", "BrC1CC1"),
    (t._ALKYL, "N#CCc1ccccc1", "BrCC1CCCC1"),
    (t._ALKYL, "N#CCc1ccccc1O", "BrC1CCCC1"),
    (t._ALKYL, "CCC#N", "BrC1CCCC1"),
    (t._HYDRATE, "N#CCCC#N", "O"),
    (t._HYDRATE, "CC(=O)C#N", "O"),
    (t._HYDRATE, "CCC#N", "CO"),
    (t._SULFONYL, "CS(=O)(=O)Cl", "NCC1CCNCC1"),
    (t._SULFONYL, "CS(=O)(=O)Cl", "Nc1ccc(CCNC)cc1"),
    (t._SULFONYL, "CS(=O)(=O)Cl", "Nc1ccc(C2CCNC(=O)C2)cc1"),
    (t._SULFONYL, "CS(=O)(=O)Cl", "Nc1ccc(C2CCNCC2)c(N)c1"),
])
def test_outside_partner_scope(name, first, second):
    assert not octk.reaction_outcomes(first, name, second)["outcomes"]
