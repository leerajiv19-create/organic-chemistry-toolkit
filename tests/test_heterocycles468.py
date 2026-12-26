"""Exact donor origins, orientation and competition in net five-ring closures."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _heterocycles468 as t


@pytest.mark.parametrize("name,feeds,products", [
    (t._OXA, ("Fc1ccc([13C](=[18O])[15NH]N)cc1", "Br[13C]#[15N]"),
     ("Fc1ccc(-[13c]2[15n]n[13c]([15NH2])[18o]2)cc1", "Br")),
    (t._OXA, ("C[C@H](F)CC(=O)NN", "N#CBr"), ("C[C@H](F)Cc1nnc(N)o1", "Br")),
    (t._THIA, ("CC[13C](=O)O", "[15NH2]N[13C](=[34S])[15NH2]"),
     ("CC[13c]1[15n]n[13c]([15NH2])[34s]1", "O", "O")),
    (t._THIA, ("O=C(O)c1cccnc1", "NC(=S)NN"), ("Nc1nnc(-c2cccnc2)s1", "O", "O")),
    (t._BENZIM, ("CC[15NH]c1cc(F)ccc1N[13C](=O)C",),
     ("CC[15n]1[13c](C)nc2ccc(F)cc21", "O")),
    (t._BENZIM, ("O=CNc1ccccc1Nc1ccccc1",), ("c1ccc(-n2cnc3ccccc32)cc1", "O")),
    (t._BENZIM, ("O=C(c1ccccc1)Nc1ccccc1NC[C@@H](F)C",),
     ("c1ccc(-c2nc3ccccc3n2C[C@@H](F)C)cc1", "O")),
])
def test_exact_closure_and_replayed_inverse(name, feeds, products):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert not report["blocked"] and not report["invalid_outcomes"]
    assert list(map(Counter, report["outcomes"])) == [Counter(map(Chem.CanonSmiles, products))]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and Counter(c["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("name,feeds,products", [
    (t._THIA, ("CC(=[18O])[17OH]", "NNC(=S)N"), ("Cc1nnc(N)s1", "[18OH2]", "[17OH2]")),
    (t._BENZIM, ("CNc1ccccc1NC(=[18O])C",), ("Cn1c(C)nc2ccccc21", "[18OH2]")),
    (t._OXA, ("CCC(=O)NN", "[81Br]C#N"), ("CCc1nnc(N)o1", "[81BrH]")),
])
def test_labels_lost_from_ring(name, feeds, products):
    result = octk.reaction_outcomes(feeds[0], name, *feeds[1:])
    assert list(map(Counter, result["outcomes"])) == [Counter(map(Chem.CanonSmiles, products))]


@pytest.mark.parametrize("name,feeds", [
    (t._OXA, ("CC(=O)NNC", "BrC#N")),
    (t._OXA, ("NCC(=O)NN", "BrC#N")),
    (t._OXA, ("CN(C)CC(=O)NN", "BrC#N")),
    (t._OXA, ("CC(=O)NN", "CC#N")),
    (t._THIA, ("O=C(O)CCC(=O)O", "NNC(=S)N")),
    (t._THIA, ("NCC(=O)O", "NNC(=S)N")),
    (t._THIA, ("CC(=O)O", "NNC(=O)N")),
    (t._BENZIM, ("CNc1cccc(NC(C)=O)c1",)),
    (t._BENZIM, ("CNc1ccccc1C(=O)N",)),
    (t._BENZIM, ("CNc1cccc(NC)c1NC(C)=O",)),
    (t._BENZIM, ("CNc1ccccc1NC(=O)OC",)),
])
def test_competition_and_wrong_connectivity(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]
