"""A temporary acyl arm must be supplied and then removed in its own step."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def plan(target, feeds, steps=3, **kwargs):
    return octk.plan_retrosynthesis(
        target, feeds, stock_only=True, carbon_stock=True, strict_stereo=True,
        max_steps=steps, max_nodes=30, first_match=True, forward_depth=1,
        review_competition=True, show=False, **kwargs,
    )


@pytest.mark.parametrize("arm", ["C", "CCC", "COc1ccc(cc1)"])
def test_distinguish_carbonyl_from_thiocarbonyl(arm):
    feeds = ["Nc1ccccc1", arm + "[13C](=O)N=[13C]=S", "CC(=O)CBr"]
    goal = "Cc1cs[13c](Nc2ccccc2)n1"
    capture, release, ring = plan(goal, feeds)["steps"].itertuples()
    assert capture.reaction == "primary amine addition to acyl isothiocyanate"
    assert release.reaction == "amide hydrolysis" and release.inputs == (capture.product,)
    assert release.coproducts == (Chem.CanonSmiles(arm + "[13C](=O)O"),)
    assert release.product in ring.inputs and len(ring.other_products) == 1
    assert Counter(v[1] for v in ring.route_origins.values()) == dict(zip(map(Chem.CanonSmiles, feeds), (6, 1, 3)))
    assert not plan(goal, feeds, 2)["found"]
    assert not plan(goal, feeds, exclude=["amide hydrolysis"])["found"]
    assert not plan(goal, [feeds[0], feeds[1].replace("N=[13C]", "N=C"), feeds[2]])["found"]
