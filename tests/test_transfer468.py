"""Stock-supported queue hints, independent isotopes and site competition."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _condensations468 as c, _partners468 as p, _heterocycles468 as h
from organic_chemistry_toolkit._frontier import _has_stock_motif, _stock_motifs
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("name,feeds,expected", [
    (c._REDUCE[0], ("CC(=O)[13CH]=Cc1ccccc1",), ("CC(=O)[13CH2]Cc1ccccc1",)),
    (c._REDUCE[1], ("CC(=O)[13C](C)=Cc1ccccc1",), ("CC(=O)[13CH](C)Cc1ccccc1",)),
    (c._KETO[0], ("CCC(=[18O])C", "CO[15NH2]"), ("CCC(=[15N]OC)C", "[18OH2]")),
    (c._KETO[1], ("O=C1CCCCC1", "CCON"), ("CCON=C1CCCCC1", "O")),
    (c._MANNICH, ("CN(C)[13CH2][18OH]", "c1ccc2nccn2c1"),
     ("CN(C)[13CH2]c1cnc2ccccn12", "[18OH2]")),
    (c._OXIME, ("Fc1ccc(C(C)=O)cc1", "CC(C)=N[18OH]"),
     ("CC(C)=N[18O]c1ccc(C(C)=O)cc1", "F")),
    (c._CHROMAN, ("C[13C](=O)c1ccccc1[18OH]", "O=C1CCCC1"),
     ("O=[13C]1CC2(CCCC2)[18O]c2ccccc21", "O")),
    (c._TZD, ("O=[13CH]c1ccc(OC)cc1", "O=C1CSC(=O)N1"),
     ("COc1ccc([13CH]=C2SC(=O)NC2=O)cc1", "O")),
    (c._COUMARIN[0], ("O=[13CH]c1ccccc1O", "COC(=O)CC(=O)OC"),
     ("COC(=O)c1[13cH]c2ccccc2oc1=O", "CO", "O")),
    (c._COUMARIN[1], ("O=Cc1ccccc1O", "CCOC(=O)CC(=O)OCC"),
     ("CCOC(=O)c1cc2ccccc2oc1=O", "CCO", "O")),
    (p._BROMO, ("[13CH3]C(=O)c1ccc(Cl)cc1", "BrBr"), ("Br[13CH2]C(=O)c1ccc(Cl)cc1", "Br")),
    (p._DEOXY, ("CCOC(=O)C(C)(C)[C@H](O)c1ccc(F)cc1",),
     ("CCOC(=O)C(C)(C)Cc1ccc(F)cc1", "O")),
    (h._NITROSO, ("CCc1nc(N)c([15N]=O)c(=O)[nH]1",),
     ("CCc1nc(N)c([15NH2])c(=O)[nH]1", "O")),
])
def test_transfers(name, feeds, expected):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert not report["invalid_outcomes"] and not report["major_outcomes"]
    assert list(map(Counter, report["outcomes"])) == [Counter(map(Chem.CanonSmiles, expected))]
    assert any(row["forward_status"] == "exact_match" and row["forward_reaction"] == name
               for row in octk.retrosynthesis(expected[0], return_details=True))


@pytest.mark.parametrize("hand,inverted", [("@", "@@"), ("@@", "@"), ("", "")])
def test_inversion_with_identical_neighbour_order(hand, inverted):
    start = f"C[C{hand}H](Br)C(=O)OCC"
    goal = Chem.CanonSmiles(f"C[C{inverted}H]([18O]c1ccccc1)C(=O)OCC")
    mol = Chem.MolFromSmiles(start)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        result = octk.reaction_outcomes(feed, p._ETHER, "[18OH]c1ccccc1")
        assert result["outcomes"] == [("Br", goal)]
    assert any(row["forward_reaction"] == p._ETHER and Chem.CanonSmiles(start) in row["precursors"]
               for row in octk.retrosynthesis(goal, return_details=True))


def test_sulfonyl_alternatives_keep_the_same_partner_and_coproduct():
    feeds = ("CS(=O)(=O)Cl", "Nc1ccc(C2CCNCC2)c(NC)c1")
    groups = [octk.reaction_outcomes(feeds[0], n, feeds[1])["outcomes"][0] for n in p._SITES]
    assert len(set(groups)) == 3
    for name, group in zip(p._SITES, groups):
        step = _step(feeds, name, next(s for s in group if s != "Cl"), "")
        assert step["selectivity"] == "unranked"
        assert set(step["other_products"]) == set(groups) - {group}


@pytest.mark.parametrize("name,donor,wrong", [
    (c._FORMYL, "CN(C)[13CH]=O", "CN(C)C(=O)C"),
    (c._BROMO, "BrBr", "CBr"),
])
def test_phenol_open_positions(name, donor, wrong):
    report = octk.reaction_outcomes("Oc1ccccc1", name, donor)
    assert len(report["outcomes"]) == 2 and not report["major_outcomes"]
    assert not octk.reaction_outcomes("Oc1ccccc1", name, wrong)["outcomes"]
    if name == c._FORMYL:
        assert all(any("[13CH]" in s for s in group) for group in report["outcomes"])


def test_both_amidine_orientations_and_exact_alcohol():
    for name, tail in zip(h._TRAUBE, ("C", "CC")):
        result = octk.reaction_outcomes("CC(=[15NH])N", name, tail+"OC(=O)C(C#N)=NO")
        assert not result["major_outcomes"]
        assert {tuple(sorted(group)) for group in result["outcomes"]} == {
            tuple(sorted((Chem.CanonSmiles(s), tail+"O"))) for s in (
                "Cc1[15n]c(N)c(N=O)c(=O)[nH]1", "Cc1nc(N)c(N=O)c(=O)[15nH]1")}


def test_donor_hint_requires_retained_isotope_and_respects_exclusion():
    mol = Chem.MolFromSmiles("O=C1NC(=O)[13C](=Cc2ccccc2)S1")
    donor = "O=C1[13CH2]SC(=O)N1"
    assert _has_stock_motif(mol, _stock_motifs([donor], ()))
    assert not _has_stock_motif(mol, _stock_motifs([donor], (c._TZD,)))
    assert not _has_stock_motif(mol, _stock_motifs(["O=C1CSC(=O)N1"], ()))
    assert not _has_stock_motif(mol, _stock_motifs([donor+".O"], ()))


@pytest.mark.parametrize("name,feeds", [
    (p._ETHER, ("CC(Cl)C(=O)OC", "Oc1ccccc1")),
    (p._DEOXY, ("CCOC(=O)CC(O)c1ccccc1",)),
    (c._OXIME, ("Fc1cccc(C#N)c1", "CC(C)=NO")),
    (c._TZD, ("O=CCC=O", "O=C1CSC(=O)N1")),
    (c._REDUCE[0], ("C=CC(=O)C=Cc1ccccc1",)),
    (c._MANNICH, ("CNC", "c1ccc2nccn2c1")),
    (c._CHROMAN, ("CC(=O)c1ccc(O)cc1", "CC(C)=O")),
    (c._COUMARIN[1], ("O=Cc1ccccc1O", "COC(=O)CC(=O)OCC")),
    (h._TRAUBE[0], ("CC(=N)N", "COC(=O)CC#N")),
])
def test_reject_wrong_connectivity_or_competition(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]
