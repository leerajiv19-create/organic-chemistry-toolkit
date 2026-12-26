"""Specific zinc alkynylation without relaxing generic acetylide checks."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _PROPIOLATE
from organic_chemistry_toolkit.route_planner import _step


DONOR = "C#CC(=O)OC"
ALDEHYDE = "O=Cc1ccccc1"
ALCOHOL = "COC(=O)C#CC(O)c1ccccc1"
ACID = "O=C(O)C#CC(=O)c1ccccc1"


def plan(target, feeds, depth=1, **options):
    return octk.plan_retrosynthesis(
        target, feeds, max_steps=depth, max_nodes=30, stock_only=True,
        strict_stereo=True, first_match=True, review_competition=True, show=False, **options)


@pytest.mark.parametrize("donor", [
    "C#CC(=O)OCC", "C#CC(=O)O", "C#CC(N)=O", "CC#CC(=O)OC", "C#CC", "C#C",
    "C#CCOC", "C#CCC(=O)OC", "[C-]#CC(=O)OC", DONOR + ".O",
])
def test_methyl_propiolate_is_an_exact_partner(donor):
    assert not octk.reaction_outcomes(donor, _PROPIOLATE, ALDEHYDE)["outcomes"]


@pytest.mark.parametrize("electrophile", [
    "C=O", "CC(C)=O", "OC=O", "COC=O", "CC(=O)Cl", "O=CC=O", "O=CC(C)=O",
    "O=Cc1ccc(O)cc1", "O=Cc1ccc(N)cc1", "O=Cc1ccc(C#N)cc1", "O=CC1CO1",
    "O=CC#CC", "O=Cc1ccc(C(=O)OC)cc1", ALDEHYDE + ".O",
])
def test_no_wrong_carbonyl_or_unreviewed_competition(electrophile):
    assert not octk.reaction_outcomes(DONOR, _PROPIOLATE, electrophile)["outcomes"]


@pytest.mark.parametrize("side", ["c1ccccc1", "C1CC1", "CC", "/C=C/C", "/C=C\\C",
                                  "C[C@H](F)C", "C[C@@H](F)C", "CC(F)C"])
def test_both_faces_preserve_remote_stereo_and_alkene_geometry(side):
    substrate = "O=C" + side
    expected = {(Chem.CanonSmiles(f"COC(=O)C#C[C{tag}H](O)" + side),) for tag in ("@", "@@")}
    witness = (Chem.CanonSmiles("COC(=O)C#CC(O)" + side),)
    mol = Chem.MolFromSmiles(substrate)
    for feed in (substrate, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        report = octk.reaction_outcomes(DONOR, _PROPIOLATE, feed, enumerate_faces=True)
        assert set(report["product_outcomes"]) == expected
        assert not report["major_outcomes"]
        assert set(report["outcomes"]) == expected | {witness}
        assert octk.reaction_outcomes(DONOR, _PROPIOLATE, feed)["outcomes"] == [witness]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_unspecified_ligand_does_not_solve_single_enantiomer(tag):
    target = f"COC(=O)C#C[C{tag}H](O)c1ccccc1"
    assert not plan(target, [DONOR, ALDEHYDE])["found"]


def test_isotopes_and_carbon_sources_survive_exact_reverse_search():
    donor = "[13CH]#CC(=O)O[13CH3]"
    aldehyde = "[18O]=[13CH]c1ccccc1"
    target = "[13CH3]OC(=O)C#[13C][13CH]([18OH])c1ccccc1"
    assert octk.reaction_outcomes(donor, _PROPIOLATE, aldehyde)["outcomes"] == [(target,)]
    route = plan(target, [aldehyde, donor], forward_depth=0, carbon_stock=True)
    step, = route["steps"].itertuples()
    assert step.inputs == (donor, aldehyde) and step.check == "exact_match"
    assert step.route_origins[5] == ("starting material", donor, 0)
    assert step.route_origins[6] == ("starting material", aldehyde, 1)
    assert not plan(target, [DONOR, aldehyde], carbon_stock=True)["found"]


def test_ester_guard_still_applies_to_generic_acetylide():
    generic = "acetylide carbonyl addition"
    assert not _step((DONOR, ALDEHYDE), generic, ALCOHOL, "Check ester")
    assert _step(("C#CC", ALDEHYDE), generic, "CC#CC(O)c1ccccc1", "No ester")
    assert not plan(ALCOHOL, [DONOR, ALDEHYDE], exclude=[_PROPIOLATE])["found"]
    assert not plan(ALCOHOL, [ALDEHYDE])["found"]


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("trace", [False, True])
def test_alcohol_oxidation_then_ester_hydrolysis(mode, trace):
    route = plan(ACID, [ALDEHYDE, DONOR], depth=3, search=mode, carbon_stock=trace)
    first, second, last = route["steps"].itertuples()
    assert first.reaction == _PROPIOLATE and first.product == ALCOHOL
    assert "Me2Zn" in first.conditions and "ProPhenol" in first.conditions
    assert "methyl transfer" in str(first.cautions)
    assert second.product == "COC(=O)C#CC(=O)c1ccccc1"
    assert last.reaction == "ester hydrolysis" and last.coproducts == ("CO",)
    assert "activated alkyne" in str(last.cautions)
    assert Counter(x[1] for x in first.route_origins.values()) == {DONOR: 4, ALDEHYDE: 7}
    assert Counter(x[1] for x in last.route_origins.values()) == {DONOR: 3, ALDEHYDE: 7}
