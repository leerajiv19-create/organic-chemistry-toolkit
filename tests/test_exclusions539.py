import pytest
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._diimide537 import _REDUCE


@pytest.mark.parametrize("depth", [0, 1])
def test_reduction_exclusions(depth):
    def plan(final, exclude):
        return octk.plan_retrosynthesis("CCCC", ["C=CCC"], max_steps=1, carbon_stock=True,
            forward_depth=depth, final_reaction=final, exclude=exclude, show=False)["found"]
    assert plan(_REDUCE, [])
    assert not plan(_REDUCE, "alkene hydrogenation")
    assert not plan(_REDUCE, _REDUCE)
    if depth:
        assert plan("alkene hydrogenation", _REDUCE)
