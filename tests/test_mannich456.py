"""Mannich atom sources, retained stereochemistry and donor scope."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._mannich456 import _MANNICH
from organic_chemistry_toolkit.route_planner import _step
from benchmarks.v1120.components410 import origins


TMS = "C=C(C)O[Si](C)(C)C"


@pytest.mark.parametrize("aldehyde,amine,enol,target", [
    ("O=Cc1ccccc1", "CN", TMS, "CNC(CC(C)=O)c1ccccc1"),
    ("CC=O", "CCN", "C[Si](C)(C)OC1=CCCC1", "CCNC(C)C1CCCC1=O"),
    ("CC=O", "Nc1ccccc1", "C[Si](C)(C)OC1=CCCCC1", "CC(Nc1ccccc1)C1CCCCC1=O"),
    ("C[13CH]=O", "C[15NH2]", "C[Si](C)(C)[18O]C(C)=[13CH2]",
     "C[15NH][13CH](C)[13CH2]C(C)=[18O]"),
])
def test_ordered_carbons_and_heteroatoms(aldehyde, amine, enol, target):
    stock = [aldehyde, amine, enol]
    plan = octk.plan_retrosynthesis(target, stock, stock_only=True, carbon_stock=True,
                                   max_steps=2, max_nodes=30, forward_depth=0, show=False)
    first, second = plan["steps"].itertuples()
    assert (first.reaction, second.reaction) == ("imine formation", _MANNICH)
    assert first.forward_product in second.inputs
    assert second.forward_product == Chem.CanonSmiles(target)
    assert {v[1] for v in second.route_origins.values()} == set(map(Chem.CanonSmiles, stock))
    for row in (first, second):
        step = _step(row.inputs, row.reaction, row.forward_product, "test")
        assert origins.verify(step, row.inputs, row.forward_product)


@pytest.mark.parametrize("imine,donor", [
    ("CN=C(C)C", TMS), ("N=CC", TMS), ("O=CC=NC", TMS), ("NCCN=CC", TMS),
    ("CN=CC", "CC(C)=O"), ("CN=CC", "C=C(C)OC"), ("CN=CC", "C=C(O[Si](C)(C)C)OC"),
    ("CN=CC", "C=C(C)O[Si](C)(C)C.C"), ("CN=CC", "CC=C(C)O[Si](C)(C)C"),
    ("CN=CC", "C[Si](C)(C)OC1=CCCCCC1"), ("CN=CC", "C=C(C)O[Si](C)(C)CC"),
    ("CN=CC", "C=C(CO)O[Si](C)(C)C"),
])
def test_donor_and_electrophile_limits(imine, donor):
    assert not octk.reaction_outcomes(imine, _MANNICH, donor)["outcomes"]


@pytest.mark.parametrize("amine", ["CC(N)=O", "NC(=O)OCC", "NC#N", "C[NH3+]", "CN(C)C"])
def test_imine_requires_a_free_primary_amine(amine):
    assert not octk.reaction_outcomes("CC=O", "imine formation", amine)["outcomes"]


@pytest.mark.parametrize("side", ["@", "@@"])
def test_no_assigned_new_face(side):
    imine = f"C[C{side}H](F)CN=CC"
    result = octk.reaction_outcomes(imine, _MANNICH, TMS)
    target = Chem.CanonSmiles(f"C[C{side}H](F)CNC(C)CC(C)=O")
    assert result["outcomes"] == [(target,)]
    assert not result["major_outcomes"]
    specified = Chem.CanonSmiles(f"C[C{side}H](F)CN[C@H](C)CC(C)=O")
    step = _step((imine, TMS), _MANNICH, specified, "test")
    assert not step or step["check"] != "exact_match"
