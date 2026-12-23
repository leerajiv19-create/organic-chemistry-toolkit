"""Joint reduction, carbon transfer and competing nucleophiles."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


JOINT = "LiAlH4 ester and nitrile reduction"
CARB = "LiAlH4 alkyl carbamate reduction"
BOC = "explicit Boc2O amine protection"
DONOR = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"


def plan(goal, feeds, **opts):
    limits = dict(max_steps=2, max_nodes=30, forward_depth=1, carbon_stock=True,
                  first_match=True, show=False)
    return octk.plan_retrosynthesis(goal, feeds, **(limits | opts))


@pytest.mark.parametrize("feed,amino,alcohol", [
    ("C[18O][13C](=O)CCC#N", "NCCC[13CH2]O", "C[18OH]"),
    ("CCOC(=[18O])c1ccc([13C]#[15N])cc1", "[15NH2][13CH2]c1ccc(C[18OH])cc1", "CCO"),
    ("COC(=O)C[C@H](C)CC#N", "OCC[C@H](C)CCN", "CO"),
])
def test_excess_hydride_reduces_both(feed, amino, alcohol):
    expected = tuple(sorted(map(Chem.CanonSmiles, (amino, alcohol))))
    mol = Chem.MolFromSmiles(feed)
    for substrate in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert octk.reaction_outcomes(substrate, JOINT)["outcomes"] == [expected]
    assert plan(amino, [feed], max_steps=1)["steps"].reaction.tolist() == [JOINT]
    assert not plan(amino, [feed], max_steps=1, exclude=[JOINT])["found"]


@pytest.mark.parametrize("bad", [
    "CC(=O)OCCC#N", "COC(=O)CC.CC#N", "O=C1OCC(C#N)C1",
    "COC(=O)C(C#N)C#N", "COC(=O)C(C#N)C(=O)OC", "COC(=O)C(C#N)C(=O)C",
    "COC(=O)C(C#N)C(=O)N", "COC(=O)C(C#N)CBr", "COC(=O)C(C#N)C1CO1",
])
def test_no_fragment_or_partial_reduction_shortcut(bad):
    assert not octk.reaction_outcomes(bad, JOINT)["outcomes"]


@pytest.mark.parametrize("feed,goal,first", [
    ("COC(=O)C1(C#N)CCCCC1", "CC(C)(C)OC(=O)NCC1(CO)CCCCC1", JOINT),
    ("CCO[13C](=O)NCCO", "CC(C)(C)OC(=O)N([13CH3])CCO", CARB),
])
def test_prepare_amino_alcohol_before_explicit_transfer(feed, goal, first):
    result = plan(goal, [DONOR, feed])
    start, finish = result["steps"].itertuples()
    assert [start.reaction, finish.reaction] == [first, BOC]
    assert start.product in finish.inputs and set(finish.coproducts) == {"O=C=O", "CC(C)(C)O"}
    assert sum(ref[1] == Chem.CanonSmiles(DONOR) for ref in finish.route_origins.values()) == 5
    assert any("O-acylation" in note for note in finish.cautions)
    for opts in (dict(max_steps=1), dict(exclude=[first]), dict(exclude=[BOC])):
        assert not plan(goal, [DONOR, feed], **opts)["found"]
    assert not plan(goal, [feed])["found"]


@pytest.mark.parametrize("bad", ["CNC(=O)OC(C)(C)C", "COC(=O)NCC#N", "O=C1NCCO1",
                                 "CCOC(=O)NCC(=O)O", "CCOC(=O)NCCCl"])
def test_carbamate_scope(bad):
    assert not octk.reaction_outcomes(bad, CARB)["outcomes"]


@pytest.mark.parametrize("bad", ["NCCN", "NCCS", "NCC(O)CO", "NCC(=O)O", "Nc1ccc(O)cc1"])
def test_no_unsupported_boc_site(bad):
    assert not octk.reaction_outcomes(bad, BOC, DONOR)["outcomes"]


def test_acylate_before_oxidation():
    feed = "CCOC(=O)C[C@H](N)CC"
    goal = "CCC(=O)N[C@@H](CC=O)CC"
    result = plan(goal, [feed, "CCC(=O)Cl"], max_steps=3)
    assert result["steps"].reaction.tolist() == [
        "LiAlH4 ester reduction", "acid chloride aminolysis", "PCC primary alcohol oxidation"]
    assert not _step(("NCCCO",), "PCC primary alcohol oxidation", "NCCC=O", "test")
    assert _step(("CN(C)CCCO",), "PCC primary alcohol oxidation", "CN(C)CCC=O", "test")


@pytest.mark.parametrize("ring,target", [
    ("O=C1CCc2ccccc2N1", "O=C1CCc2ccccc2N1[13CH3]"),
    ("O=C1Nc2ccccc2C1", "O=C1N([13CH3])c2ccccc2C1"),
])
def test_fused_lactam_ring_survives(ring, target):
    result = plan(target, [ring, "[13CH3]I"], max_steps=1, forward_depth=0)
    assert result["steps"].reaction.tolist() == ["lactam N-alkylation"]
    assert not plan(target, [ring, "CI"], max_steps=1)["found"]


def test_carbonyl_of_chloroformate_becomes_methyl():
    feeds = ["NCC[C@H](C)O", "CO[13C](=O)Cl", DONOR]
    goal = "[13CH3]N(CC[C@H](C)O)C(=O)OC(C)(C)C"
    steps = plan(goal, feeds, max_steps=3)["steps"]
    assert steps.reaction.tolist() == ["acid chloride aminolysis", CARB, BOC]
    assert steps.iloc[1].coproducts == ("CO",)
    assert sum(ref[1] == Chem.CanonSmiles(feeds[1]) for ref in steps.iloc[-1].route_origins.values()) == 1
    assert not plan(goal, [feeds[0], "COC(=O)Cl", DONOR], max_steps=3)["found"]
    assert not plan(goal, feeds, max_steps=3, forward_depth=0)["found"]
