"""Exact backbone geometry, donor identity and net hydrolysis fragments."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aminoalcohol480 as rules


def plan(target, stock, depth):
    return octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
                                    strict_stereo=True, first_match=True, max_nodes=30,
                                    max_steps=depth, forward_depth=1, show=False)


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


@pytest.mark.parametrize("chain", [
    "[C@H](C)[C@@H](CC)", "[C@@H](C)[C@H](CC)", "C(C)C(CC)",
    "CC", "[C@](C)(C[C@@H](F)C)C",
])
def test_backbone_geometry_and_cuts(chain):
    mask = f"CC(C)(C)OC(=O)[15N]1{chain}[18O]C1(C)C"
    free = f"[15NH2]{chain}[18OH]"
    goal = f"N[13C]1=[15N]{chain}[18O]1"
    for rule, feeds, target, coproducts in (
        (rules._RELEASE, [mask], free, ("CC(=O)C", "O=C=O", "CC(C)(C)O")),
        (rules._CLOSURE, [free, "Br[13C]#N"], goal, ("Br",)),
    ):
        mol = Chem.MolFromSmiles(feeds[0])
        reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
        for substrate in (feeds[0], Chem.MolToSmiles(reversed_mol, canonical=False)):
            result = octk.reaction_outcomes(substrate, rule, *feeds[1:])
            assert result["outcomes"] == [group(target, *coproducts)]
        assert any(c["forward_reaction"] == rule and c["forward_status"] == "exact_match"
                   and tuple(sorted(c["precursors"])) == group(*feeds)
                   for c in octk.retrosynthesis(target, return_details=True))


def test_acetal_carbon_becomes_planar_and_boc_is_lost():
    for stereo in ("@", "@@"):
        feed = f"CC(C)(C)[18O][13C](=O)N1[C@H](C)CO[13C{stereo}H]1c1ccccc1"
        assert octk.reaction_outcomes(feed, rules._RELEASE)["outcomes"] == [
            group("N[C@H](C)CO", "O=[13CH]c1ccccc1", "O=[13C]=[18O]", "CC(C)(C)O")]


def test_exact_two_step_stock():
    mask = "CC(C)(C)OC(=O)N1[C@H](CC)COC1(C)C"
    donor = "Br[13C]#[15N]"
    goal = "[15NH2][13C]1=N[C@H](CC)CO1"
    steps = plan(goal, [mask, donor], 2)["steps"]
    assert steps.reaction.tolist() == list(rules._STEPS)
    assert Counter(v[1] for v in steps.iloc[-1].route_origins.values()) == {
        Chem.CanonSmiles(mask): 4, Chem.CanonSmiles(donor): 1}
    for feeds in ([mask], [mask, "BrC#N"], [mask, "Cl[13C]#[15N]"],
                  [mask.replace("@", "@@"), donor], [mask.replace("[C@H]", "C"), donor]):
        assert not plan(goal, feeds, 2)["found"]


@pytest.mark.parametrize("feed", [
    "CNCCO", "NCCCO", "NCCOC", "NCC(O)CO", "NCC(O)CN", "NCC(O)CS",
    "NCC(O)C=O", "NCC(O)CBr", "NC1CCCCC1O", "[NH3+]CCO", "NCC(O)OC",
])
def test_closure_competition_and_scope(feed):
    assert not octk.reaction_outcomes(feed, rules._CLOSURE, "BrC#N")["outcomes"]


@pytest.mark.parametrize("feed", [
    "CC(C)(C)OC(=O)NCCO", "CCOC(=O)N1CCOC1", "CC(C)(C)OC(=O)N1CCCOC1",
    "CC(C)(C)OC(=O)N1CCOC1=O", "CC(C)(C)OC(=O)N1C(COC(OC)C)COC1",
])
def test_hydrolysis_scope(feed):
    assert not octk.reaction_outcomes(feed, rules._RELEASE)["outcomes"]
