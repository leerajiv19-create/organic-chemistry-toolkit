"""One-pot acid capture: atom origins, regiochemistry and masking order."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _BENZOXAZOLE


PHENOL = "Nc1ccccc1O"
ESTER = "COC(=O)C1CCN(C(=O)OC(C)(C)C)CC1"
TARGET = "N1CCC(CC1)c1nc2ccccc2o1"
ORDER = ("ester hydrolysis", _BENZOXAZOLE, "Boc deprotection")


def plan(target=TARGET, stock=(ESTER, PHENOL), depth=3, **options):
    return octk.plan_retrosynthesis(
        target, list(stock), max_steps=depth, max_nodes=30, first_match=True,
        stock_only=True, carbon_stock=True, strict_stereo=True,
        review_competition=True, show=False, **options)


def atoms(*feeds):
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for s in feeds
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def test_acid_carbon_but_not_acid_oxygens_enters_ring():
    acid = "C[13C](=[17O])[17OH]"
    partner = "[15NH2]c1cc(F)ccc1[18OH]"
    expected = ("C[13c]1[15n]c2cc(F)ccc2[18o]1", "[17OH2]", "[17OH2]")
    mol = Chem.MolFromSmiles(partner)
    for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(acid, _BENZOXAZOLE, feed)
        assert report["outcomes"] == [expected] and not report["major_outcomes"]
    assert atoms(acid, partner) == atoms(*expected)


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_reverse_recovers_both_partners_and_preserves_stereo(tag):
    acid = f"C[C{tag}H](F)C[13C](=O)O"
    partner = "Nc1ccc(Br)cc1[18OH]"
    target = f"C[C{tag}H](F)C[13c]1nc2ccc(Br)cc2[18o]1"
    step, = plan(target, [acid, partner], 1, forward_depth=0)["steps"].itertuples()
    assert step.reaction == _BENZOXAZOLE and step.check == "exact_match"
    assert step.inputs == tuple(map(Chem.CanonSmiles, (acid, partner)))
    assert step.coproducts == ("O", "O")
    assert not plan(target, [acid.replace(tag, "@@" if tag == "@" else "@"), partner], 1)["found"]
    assert not plan(target, [acid.replace("[13C]", "C"), partner], 1)["found"]


@pytest.mark.parametrize("partner", [
    "Nc1cccc(O)c1", "Nc1ccc(O)cc1", "CNc1ccccc1O", "Nc1ccccc1OC",
    "Nc1ccccc1S", "Nc1ccccc1N", "Nc1cccnc1O", "Nc1c(O)cccc1O",
    "Nc1ccc(N)cc1O", "Nc1cc(C=O)ccc1O", "NC1CCCCC1O", "Nc1ccccc1.O",
    "Nc1ccccc1[O-]", "[NH3+]c1ccccc1O", "Nc1ccccc1O.Cl",
])
def test_free_adjacent_sites_on_one_benzene_required(partner):
    assert not octk.reaction_outcomes("CC(=O)O", _BENZOXAZOLE, partner)["outcomes"]


@pytest.mark.parametrize("acid", [
    "O=CO", "CC(=O)OC", "CC(=O)Cl", "CC(=O)N", "CC(=O)[O-]", "CC=O",
    "OC(=O)CCC(=O)O", "NCC(=O)O", "CC(=O)CC(=O)O", "OCC(=O)O",
    "O=C(O)C1CCNCC1", "CN(C)CC(=O)O", "O=C(O)C1CO1", "CC(=O)O.O",
])
def test_no_wrong_acyl_source_or_unreviewed_competitor(acid):
    assert not octk.reaction_outcomes(acid, _BENZOXAZOLE, PHENOL)["outcomes"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
def test_ester_hydrolysis_and_boc_removal_are_separate(mode):
    first, closure, last = plan(search=mode)["steps"].itertuples()
    assert (first.reaction, closure.reaction, last.reaction) == ORDER
    assert first.coproducts == ("CO",)
    assert closure.inputs == (first.product, PHENOL)
    assert "Deoxo-Fluor" in closure.conditions
    assert "Boc survival" in str(closure.cautions)
    assert last.inputs == (closure.product,)
    assert last.product == Chem.CanonSmiles(TARGET)
    assert Counter(v[1] for v in last.route_origins.values()) == {Chem.CanonSmiles(ESTER): 6, PHENOL: 6}


@pytest.mark.parametrize("options", [
    {"depth": 2}, {"stock": [PHENOL]}, {"stock": [ESTER]}, {"protection": False},
    *({"exclude": [name]} for name in ORDER),
])
def test_no_shortcut_through_protected_or_missing_feeds(options):
    assert not plan(**options)["found"]
