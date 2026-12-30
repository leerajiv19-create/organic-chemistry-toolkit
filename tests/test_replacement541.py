"""Supply the sacrificial arm before proposing carbon replacement."""
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._diol509 import _CLEAVE


def test_real_labelled_diol_can_still_feed_methylenation():
    feed = "[17OH][13CH2]C1(O)CCCC1"
    args = dict(max_steps=2, max_nodes=30, stock_only=True, first_match=True,
                final_reaction="Wittig methylenation", show=False)
    plan = octk.plan_retrosynthesis("C=C1CCCC1", [feed], **args)
    first, last = plan["steps"].itertuples()
    assert first.reaction == _CLEAVE and first.coproducts == ("[13CH2]=[17O]",)
    assert last.inputs == (first.product,)
    assert plan["routes"].iloc[0].outside_stock == 1
    assert not octk.plan_retrosynthesis("C=C1CCCC1", [feed], carbon_stock=True, **args)["found"]


def test_epoxide_preparation_still_available():
    plan = octk.plan_retrosynthesis("C=C1CCCC1", ["C1CCC2(C1)CO2"], max_steps=3,
        max_nodes=30, stock_only=True, first_match=True, forward_depth=1,
        final_reaction="Wittig methylenation", show=False)
    assert list(plan["steps"].reaction) == ["epoxide hydrolysis", _CLEAVE, "Wittig methylenation"]
