"""Exact binary feeds, stereochemical limits and spectator compatibility."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _nitrile467 as t


def _check(name, inputs, products):
    row, = octk.reaction_outcomes(inputs[0], name, *inputs[1:], explain=True)["ranked_outcomes"]
    assert Counter(row["products"]) == Counter(map(Chem.CanonSmiles, products))
    refs = row["why"]["changes"]["product_origins"]
    assert Counter(ref for group in refs for ref in group) == Counter(
        (slot, atom.GetIdx()) for slot, s in enumerate(inputs) for atom in Chem.MolFromSmiles(s).GetAtoms())
    assert any(cut["forward_reaction"] == name and
               Counter(cut["precursors"]) == Counter(map(Chem.CanonSmiles, inputs))
               for cut in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("entry", list(t._families()), ids=lambda entry: entry[0])
def test_family_examples(entry):
    name, _, _, _, inputs, products = entry
    _check(name, inputs, products)


@pytest.mark.parametrize("oxo,amine,intermediate,goal", [
    ("C=O", "CCNCC", "CCN(CC)CO", "CCN(CC)CC#N"),
    ("O=Cc1ccccc1", "CNCC", "CCN(C)C(O)c1ccccc1", "CCN(C)C(C#N)c1ccccc1"),
    ("O=C1CCCCC1", "N1CCOCC1", "OC1(N2CCOCC2)CCCCC1", "N#CC1(N2CCOCC2)CCCCC1"),
    ("CCC(C)=O", "C[15NH]C", "CCC(C)(O)[15N](C)C", "CCC(C)(C#N)[15N](C)C"),
])
def test_both_binary_cuts(oxo, amine, intermediate, goal):
    _check(t._ADDITION, (oxo, amine), (intermediate,))
    _check(t._CAPTURE, (intermediate, "C#N"), (goal, "O"))


def test_iminium_erases_only_local_configuration():
    for remote in ("@", "@@"):
        for local in ("@", "@@"):
            mol = Chem.MolFromSmiles(f"C[C{remote}H](F)C[C{local}H]([18OH])N(C)C")
            for feed in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
                outcome, = octk.reaction_outcomes(feed, t._CAPTURE, "[13CH]#[15N]")["outcomes"]
                goal = f"C[C{remote}H](F)CC([13C]#[15N])N(C)C"
                assert Counter(outcome) == Counter((Chem.CanonSmiles(goal), "[18OH2]"))


def test_strecker_stock_provenance_and_exact_stereo_limit():
    def plan(goal, donor):
        return octk.plan_retrosynthesis(
            goal, ["CCC=O", "C1CCNC1", donor], max_steps=2, max_nodes=30, forward_depth=1,
            strict_stereo=True, carbon_stock=True, first_match=True, show=False)

    goal = "CCC([13C]#[15N])N1CCCC1"
    donor = "[13CH]#[15N]"
    steps = plan(goal, donor)["steps"]
    assert steps.reaction.tolist() == [t._ADDITION, t._CAPTURE]
    assert Counter(ref[1] for ref in steps.iloc[-1].route_origins.values()) == {
        "CCC=O": 3, "C1CCNC1": 4, donor: 1}
    assert not plan(goal, "[13C-]#[15N]")["found"]
    assert not plan("CC[C@H]([13C]#[15N])N1CCCC1", donor)["found"]


@pytest.mark.parametrize("start,goal", [
    ("COC(=O)N[C@@H](C)C[13C]#[15N]", "COC(=O)N[C@@H](C)C[13CH2][15NH2]"),
    ("CCOC(=O)Nc1cccc(C#N)c1", "CCOC(=O)Nc1cccc(CN)c1"),
])
def test_conditional_hydrogenation(start, goal):
    _check(t._REDUCE, (start,), (goal,))


@pytest.mark.parametrize("first,second", [
    ("CC(=O)OC", "CNC"), ("CC=O", "CCN"), ("CCC=O", "CN(C)C"),
    ("CC=O", "CC(=O)NC"), ("CC=O", "CNCc1ccc(C=O)cc1"),
    ("O=CCC=O", "CNC"), ("C=CC=O", "CNC"), ("CC=O", "CNCN"),
])
def test_incompatible_addition(first, second):
    assert not octk.reaction_outcomes(first, t._ADDITION, second)["outcomes"]


@pytest.mark.parametrize("first,second", [
    ("CC(O)N(C)C", "[C-]#N"), ("CC(O)N(C)C", "[Na+].[C-]#N"),
    ("CC(O)N(C)C", "C#N.O"), ("CC(O)N(C)C", "CC#N"),
    ("CC(O)NC", "C#N"), ("OC1CCCN1C", "C#N"), ("CC(O)N(C)C=O", "C#N"),
])
def test_exact_hcn_and_hemiaminal(first, second):
    assert not octk.reaction_outcomes(first, t._CAPTURE, second)["outcomes"]


@pytest.mark.parametrize("start", [
    "CCC#N", "CCC#N.COC(=O)NC", "N#CCCNC(=O)OCc1ccccc1", "N#CCCNC(=O)OC(C#N)C",
    "N#CCCNC(=O)OCC=C", "COC(=O)NCC(C#N)C#N", "COC(=O)NCC(C#N)C=O",
    "COC(=O)NCC(C#N)C=C", "COC(=O)NCC(C#N)CBr", "COC(=O)NCC(C#N)OCc1ccccc1",
])
def test_no_blanket_hydrogenation(start):
    assert not octk.reaction_outcomes(start, t._REDUCE)["outcomes"]
