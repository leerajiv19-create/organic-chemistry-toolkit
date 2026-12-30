"""Require cleavage before relying on a hindered ester as an acyl donor."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


def test_ordinary_aminolysis_does_not_remove_a_tert_butyl_ester():
    ester = "CCC(=O)OC(C)(C)C"
    assert not _step((ester, "CN"), "ester aminolysis", "CCC(=O)NC", "generic heat")
    assert not _step(("CN", ester), "ester aminolysis", "CCC(=O)NC", "opposite order")


def test_other_ester_can_react_with_hindered_arm_intact():
    ester = Chem.CanonSmiles("COC(=O)CCCC(=O)OC(C)(C)C")
    target = Chem.CanonSmiles("CNC(=O)CCCC(=O)OC(C)(C)C")
    step = _step((ester, "CN"), "ester aminolysis", target, "methyl ester")
    assert step and step["check"] == "exact_match"


@pytest.mark.parametrize("donor", ["CN", "CCN"])
def test_close_ring_before_acid_release_and_coupling(donor):
    chain = "CCC(=O)C(CC(=O)OC(C)(C)C)C(=O)CC"
    target = "CCc1noc(CC)c1CC(=O)N" + donor[:-1]
    result = octk.plan_retrosynthesis(
        target, [chain, "NO", donor], max_steps=3, max_nodes=30, forward_depth=1,
        strict_stereo=True, stock_only=True, first_match=True, carbon_stock=True,
        review_competition=True, show=False)
    ring, release, join = result["steps"].itertuples()
    assert ring.reaction == "4-substituted isoxazole from a 1,3-diketone and hydroxylamine"
    assert release.inputs == (ring.product,) and release.reaction == "ester hydrolysis"
    assert join.reaction == "amide formation" and release.product in join.inputs
    assert set(x[1] for x in join.route_origins.values()) == set(map(Chem.CanonSmiles, (chain, donor)))
