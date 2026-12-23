import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def _plan(start="CC1CCCCC1O", target="C=C1CCCCC1", **overrides):
    options = {"required_start": start, "stock_only": True, "max_nodes": 30, "max_steps": 4,
               "top": 2, "show": False}
    options.update(overrides)
    return plan_retrosynthesis(target, [start], **options)


@pytest.mark.parametrize("start,target,traced", [
    ("CC1CCCCC1O", "C=C1CCCCC1", False),
    ("CC1CCCCC1O", "C=C1CCCCC1", True),
    ("CC1CCCC1O", "C=C1CCCC1", True),
])
def test_alkene_migration_replays_as_minor_product(start, target, traced):
    result = _plan(start, target, carbon_stock=traced)
    assert result["found"] and not result["limited"] and result["expanded"] <= 30
    route = result["routes"].iloc[0]
    assert route.outside_stock == 0 and route.minor_steps == 1
    steps = result["steps"].query("route == 1")
    assert steps.reaction.tolist() == ["alcohol dehydration", "alkene hydration", "alcohol dehydration"]
    current = Chem.CanonSmiles(start)
    for step in steps.itertuples():
        assert step.inputs == (current,) and step.check == "exact_match"
        assert (step.product,) in reaction_outcomes(current, step.reaction)["outcomes"]
        current = step.product
    assert current == Chem.CanonSmiles(target)
    assert step.selectivity == "minor" and (steps.iloc[0]["product"],) in step.other_products
    assert set(step.route_origins.values()) == {
        ("starting material", Chem.CanonSmiles(start), atom.GetIdx())
        for atom in Chem.MolFromSmiles(Chem.CanonSmiles(start)).GetAtoms() if atom.GetAtomicNum() == 6
    }


def test_migration_requires_prepared_alkene_and_respects_limits():
    for options in ({"avoid_minor": True}, {"exclude": "alkene hydration"},
                    {"forward_depth": 0}, {"max_steps": 2}):
        assert not _plan(**options)["found"]
    limited = _plan(max_nodes=2)
    assert not limited["found"] and limited["limited"] and limited["expanded"] == 2


def test_prepared_hydration_preserves_remote_stereo():
    start = "CC[C@H](C)CCC(O)C(C)C"
    for stereo, expected in (("@", True), ("@@", False), ("", False)):
        target = f"CC[C{stereo}H](C)CCCC(O)(C)C"
        result = _plan(start, target, carbon_stock=True, max_steps=2)
        assert bool(result["found"]) is expected
