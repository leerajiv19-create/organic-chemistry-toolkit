"""Explicit acid and alkyl halide inputs, provenance and scope boundaries."""

import pytest
from rdkit import Chem

from benchmarks.v1120.components410 import origins
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes
from organic_chemistry_toolkit._carboxylate449 import _STEPS
from organic_chemistry_toolkit.route_planner import _step


BR, CL = _STEPS
ACID = "CC(=O)O"


@pytest.mark.parametrize("name,acid,halide,target", [
    (BR, ACID, "CCCBr", "CC(=O)OCCC"),
    (CL, "CCC(=O)O", "ClCc1ccccc1", "CCC(=O)OCc1ccccc1"),
    (BR, "O=C(O)c1ccccc1", "BrCC(=O)C", "CC(=O)COC(=O)c1ccccc1"),
    (CL, "C[C@H](F)C(=O)O", "ClCC(=O)OCC", "C[C@H](F)C(=O)OCC(=O)OCC"),
    (CL, ACID, "ClCC(=O)N(C)C", "CC(=O)OCC(=O)N(C)C"),
    (BR, "C[13C](=O)[18OH]", "C[13CH2]Br", "C[13C](=O)[18O][13CH2]C"),
])
def test_exact_stock_and_origins(name, acid, halide, target):
    feeds = (acid, halide)
    assert origins.verify(_step(feeds, name, target, "control"), feeds, target)
    plan = plan_retrosynthesis(target, list(feeds), max_steps=1, forward_depth=0,
                               stock_only=True, carbon_stock=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.reaction == name
    assert {ref[1] for ref in step.route_origins.values()} == set(map(Chem.CanonSmiles, feeds))


def test_formal_halide_label_and_no_preference():
    result = reaction_outcomes(ACID, BR, "[81Br]CC(=O)c1ccccc1")
    assert result["outcomes"] == [("CC(=O)OCC(=O)c1ccccc1", "[81BrH]")]
    assert not result["major_outcomes"]


@pytest.mark.parametrize("acid,halide", [
    (ACID, "CCCl"), (ACID, "CCI"), (ACID, "CBr"), (ACID, "CC(Br)C"),
    (ACID, "CC(C)(C)Br"), (ACID, "CC(C)(C)CBr"), (ACID, "Brc1ccccc1"),
    (ACID, "C=CBr"), (ACID, "C=CCBr"), (ACID, "BrCOC"), (ACID, "BrCCCl"),
    (ACID, "BrCCO"), (ACID, "BrCCN(C)C"), (ACID, "BrCC(=O)Cl"),
    (ACID, "BrCC(=O)O"), (ACID, "BrCC1CO1"), (ACID, "BrCC(=O)CC(=O)OC"),
    (ACID, "BrCC(=O)N"), (ACID, "BrCC=O"), (ACID, "BrCC#C"),
    (ACID, "BrCCOS(=O)(=O)C"), (ACID, "BrCCn1ccnc1"),
    ("CC(=O)OC", "CCBr"), ("CC(=O)[O-].[Na+]", "CCBr"), ("NC(=O)O", "CCBr"),
    ("OC(=O)CC(=O)O", "CCBr"), ("Oc1ccc(C(=O)O)cc1", "CCBr"),
    ("NCC(=O)O", "CCBr"), ("SCC(=O)O", "CCBr"), ("ClCC(=O)O", "CCBr"),
])
def test_exclusions(acid, halide):
    assert not reaction_outcomes(acid, BR, halide)["outcomes"]
