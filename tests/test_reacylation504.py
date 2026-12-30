"""Use the supplied anilide without treating its discarded arm as a donor."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


def plan(feed, target, donor="CC(=O)Cl", **overrides):
    # A quarter of the node budget is available for the two stock feeds.
    limits = dict(max_steps=3, max_nodes=8, forward_depth=1, first_match=True,
                  review_competition=True, stock_only=True, strict_stereo=True,
                  carbon_stock=True, show=False)
    return octk.plan_retrosynthesis(target, [feed, donor], **(limits | overrides))


@pytest.mark.parametrize("start,end,preparation", [
    ("C=C", "CC", "alkene hydrogenation"),
    ("C(=O)OC", "C(=O)O", "ester hydrolysis"),
])
def test_discarded_label_and_new_acyl_carbon(start, end, preparation):
    feed = f"CC[13C](=O)N(C)c1ccc({start})cc1"
    goal = f"CC(=O)N(C)c1ccc({end})cc1"
    result = plan(feed, goal)
    assert result["expanded"] == 3
    first, release, last = result["steps"].itertuples()
    assert (first.reaction, release.reaction, last.reaction) == (
        preparation, "amide hydrolysis", "acid chloride aminolysis")
    assert first.inputs == (Chem.CanonSmiles(feed),)
    assert release.inputs == (first.product,)
    assert release.coproducts == ("CC[13C](=O)O",)
    assert set(last.inputs) == {release.product, "CC(=O)Cl"}
    assert last.product == Chem.CanonSmiles(goal)
    assert sum(s == "CC(=O)Cl" for _, s, _ in last.route_origins.values()) == 2
    assert all(step.check == "exact_match" for step in (first, release, last))


@pytest.mark.parametrize("options", [
    dict(max_steps=2), dict(forward_depth=0), dict(protection=False),
    dict(exclude=["amide hydrolysis"]), dict(exclude=["alkene hydrogenation"]),
    dict(exclude=["acid chloride aminolysis"]), dict(donor="CCC(=O)Cl"),
])
def test_each_step_and_donor_are_required(options):
    assert not plan("CC[13C](=O)N(C)c1ccc(C=C)cc1", "CC(=O)N(C)c1ccc(CC)cc1", **options)["found"]
