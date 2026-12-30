"""A matching pair can reorder search but cannot supply an absent reagent."""
import pytest
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _frontier as frontier


@pytest.mark.parametrize("metal", ["[Li]", "Br[Mg]", "OB(O)", "Cl[Zn]"])
def test_both_orientations_keep_attachment_isotope_and_stereo(metal):
    donor = "C[C@H](F)c1ccc([13CH2]Br)cc1"
    partner = metal + "c1ccccc1C"
    for a, b in [(donor, partner), (partner, donor)]:
        pairs = tuple(frontier._carbon_pairs({a}, {b}))
        assert frontier._carbon_meeting("C[C@H](F)c1ccc([13CH2]c2ccccc2C)cc1", pairs)
        for wrong in ("C[C@@H](F)c1ccc([13CH2]c2ccccc2C)cc1",
                      "C[C@H](F)c1ccc(Cc2ccccc2C)cc1",
                      "C[C@H](F)c1ccc([13CH2]c2ccc(C)cc2)cc1"):
            assert not frontier._carbon_meeting(wrong, pairs)


def test_no_double_preparation_or_fluoride_hint():
    feeds = {"Brc1ccccc1", "[Li]c1ccco1"}
    assert not tuple(frontier._carbon_pairs({"Fc1ccccc1"}, feeds))
    assert not tuple(frontier._carbon_pairs(feeds, {"CCO"}))


def test_prefer_single_portion_join_without_inventing_a_feed():
    target = "Cc1ccc(Cc2ccc(Br)o2)cc1"
    stock = ["Cc1ccc(CBr)cc1", "c1ccoc1", "BrBr"]
    def plan(feeds):
        return octk.plan_retrosynthesis(target, feeds, max_steps=4, max_nodes=30,
            forward_depth=1, first_match=True, stock_only=True, carbon_stock=True, show=False)
    steps = plan(stock)["steps"]
    assert len(steps) == 3
    assert sorted(x for xs in steps["inputs"] for x in xs if x in stock) == sorted(stock)
    assert not plan(stock[1:])["found"]
