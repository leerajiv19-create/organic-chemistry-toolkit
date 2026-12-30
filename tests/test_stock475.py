"""Discount only an intact donor plus the precise prepared amine."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._frontier import _ACYL_DONOR, _acyl_meeting, _acyl_splits, _priority_function


@pytest.mark.parametrize("donor,arm", [
    ("C[34S](=O)(=O)Cl", "C[34S](=O)(=O)"),
    ("CC(C)(C)OC(=O)O[13C](=O)OC(C)(C)C", "CC(C)(C)O[13C](=O)"),
])
def test_donor_and_partner(donor, arm):
    arms = {a for a, _ in _acyl_splits(donor, _ACYL_DONOR)}
    partner = {Chem.CanonSmiles("N[C@H](F)CC")}
    assert _acyl_meeting(arm + "N[C@H](F)CC", arms, partner)
    assert not _acyl_meeting(arm + "N[C@@H](F)CC", arms, partner)
    assert not _acyl_meeting(arm + "N[C@H](F)CCC", arms, partner)
    assert not _acyl_meeting(arm.replace("34", "33").replace("13", "14") + "N[C@H](F)CC", arms, partner)
    stock = {donor, "CC#N"}
    ready = {"CCN": [(("CC#N",), "LiAlH4 nitrile reduction")]}
    def rank(n):
        return _priority_function("guided", stock, ready, max_steps=n)([], {arm+"NCC", "CCCl"})
    assert rank(3) < rank(2)


def test_protecting_group_carbons_do_not_survive_release():
    donor = "CS(=O)(=O)Cl"
    masked = "CC(C)(C)OC(=O)NCCN"
    plan = octk.plan_retrosynthesis("CS(=O)(=O)NCCN", [donor, masked], stock_only=True,
                                    carbon_stock=True, max_steps=2, forward_depth=1,
                                    first_match=True, max_nodes=30, show=False)
    coupled, released = plan["steps"].itertuples()
    assert coupled.reaction == "sulfonamide formation"
    assert released.reaction == "Boc deprotection"
    assert len(coupled.route_origins) == 8
    assert sorted(v[1] for v in released.route_origins.values()) == sorted([masked, masked, donor])


def test_protection_requires_real_carbon_source():
    donor = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"
    def plan(stock):
        return octk.plan_retrosynthesis("CCNC(=O)OC(C)(C)C", stock, stock_only=True,
                                        carbon_stock=True, max_steps=2, forward_depth=1,
                                        first_match=True, max_nodes=30, show=False)
    assert not plan(["CC#N"])["found"]
    reduction, protection = plan(["CC#N", donor])["steps"].itertuples()
    assert reduction.product == "CCN" and protection.reaction == "explicit Boc2O amine protection"
    assert sum(v[1] == donor for v in protection.route_origins.values()) == 5
