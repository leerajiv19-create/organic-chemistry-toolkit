"""Exact-stock cuts, label accounting and acyl substitution boundaries."""

import pytest
from rdkit import Chem

from benchmarks.v1120.components410 import origins
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes
from organic_chemistry_toolkit._acyl_transfer452 import _STEPS
from organic_chemistry_toolkit.route_planner import _step


PRIMARY, SECONDARY, ACYL, CARBONATE = _STEPS
MIXED = "CCC(=O)OC(=O)c1ccccc1"


@pytest.mark.parametrize("name,left,right,target", [
    (PRIMARY, "CCC(=O)Br", "Nc1ccc(Br)cc1", "CCC(=O)Nc1ccc(Br)cc1"),
    (PRIMARY, "C[13C](=[17O])Br", "C[C@H](F)C[15NH2]", "C[C@H](F)C[15NH][13C](C)=[17O]"),
    (SECONDARY, "O=C(Br)c1ccccc1", "N1CCOCC1", "O=C(N1CCOCC1)c1ccccc1"),
    (SECONDARY, "CC(C)C(=O)Br", "C[15NH]CC", "CC(C)C(=O)[15N](C)CC"),
    (ACYL, "CCC(=O)O", "O=C(Cl)c1ccccc1", MIXED),
    (ACYL, "O=C(O)c1ccccc1", "CCC(=O)Cl", MIXED),
    (ACYL, "C[13C](=O)[18OH]", "CCC(=[17O])Cl", "C[13C](=O)[18O]C(=[17O])CC"),
    (CARBONATE, "CC(C)C(=O)O", "COC(=O)Cl", "CC(C)C(=O)OC(=O)OC"),
    (CARBONATE, "CCC(=O)[18OH]", "CC(C)C[17O][13C](=O)Cl",
     "CCC(=O)[18O][13C](=O)[17O]CC(C)C"),
])
def test_exact_stock_inverse_and_replay(name, left, right, target):
    feeds = (left, right)
    assert origins.verify(_step(feeds, name, target, "control"), feeds, target)
    plan = plan_retrosynthesis(target, list(feeds), stock_only=True, carbon_stock=True,
                               max_steps=1, forward_depth=0, show=False)
    step, = plan["steps"].itertuples()
    assert step.reaction == name
    assert {ref[1] for ref in step.route_origins.values()} == set(map(Chem.CanonSmiles, feeds))


@pytest.mark.parametrize("name,left,right,products", [
    (PRIMARY, "CC(=O)[81Br]", "CN", ("CNC(C)=O", "[81BrH]")),
    (CARBONATE, "CCC(=O)O", "COC(=O)[37Cl]", ("COC(=O)OC(=O)CC", "[37ClH]")),
])
def test_formal_hx(name, left, right, products):
    result = reaction_outcomes(left, name, right)
    assert result["outcomes"] == [tuple(map(Chem.CanonSmiles, products))]
    assert not result["major_outcomes"]


@pytest.mark.parametrize("name,left,right", [
    (PRIMARY, "CCBr", "CN"), (PRIMARY, "COC(=O)Br", "CN"),
    (PRIMARY, "CC(=O)Cl", "CN"), (PRIMARY, "CC(=O)Br", "CNC"),
    (SECONDARY, "CC(=O)Br", "CN"), (SECONDARY, "CC(=O)Br", "CN(C)C"),
    (PRIMARY, "CC(=O)Br", "CC(=O)N"), (SECONDARY, "CC(=O)Br", "CC(=O)NC"),
    (PRIMARY, "CC(=O)Br", "NCCN"), (SECONDARY, "CC(=O)Br", "CNCCO"),
    (PRIMARY, "CC(=O)Br", "NCCI"), (SECONDARY, "BrCCC(=O)Br", "CNC"),
    (PRIMARY, "NCCC(=O)Br", "CN"), (PRIMARY, "C=CC(=O)Br", "CN"),
    (PRIMARY, "CC(=O)Br", "C[NH3+].[Cl-]"), (PRIMARY, "CC(=O)Br", "NCCS"),
    (ACYL, "CC(=O)O", "COC(=O)Cl"), (CARBONATE, "CC(=O)O", "CCC(=O)Cl"),
    (CARBONATE, "CC(=O)O", "O=C(Cl)Oc1ccccc1"), (ACYL, "CC(=O)O", "CCCl"),
    (ACYL, "COC(=O)O", "CC(=O)Cl"), (ACYL, "CC(=O)OC", "CC(=O)Cl"),
    (ACYL, "OC(=O)CC(=O)O", "CC(=O)Cl"), (ACYL, "NCC(=O)O", "CC(=O)Cl"),
    (ACYL, "CC(=O)O", "ClC(=O)CC(=O)Cl"), (ACYL, "CC(=O)O", "OCCC(=O)Cl"),
    (CARBONATE, "ClCCC(=O)O", "COC(=O)Cl"), (CARBONATE, "CC(=O)O", "BrCCOC(=O)Cl"),
])
def test_competition_and_wrong_partners(name, left, right):
    assert not reaction_outcomes(left, name, right)["outcomes"]
