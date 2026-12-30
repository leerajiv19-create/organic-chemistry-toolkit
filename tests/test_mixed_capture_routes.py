from copy import deepcopy

import pytest
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._scheme_graph import _from_route
from organic_chemistry_toolkit._route_competition import _competition


@pytest.fixture(scope="module")
def mixed():
    return octk.plan_retrosynthesis("COC(CC)=CC", [
        "CCC(C)=O", "CI", "CI", "CCC(=O)CC", "CC[O-].[Na+]", "CC[O-].[Na+]"],
        max_steps=2, carbon_stock=True, review_competition=True, show=False)


def test_direct_and_prepared_paths_are_separate(mixed):
    assert mixed["found"] == 2 and not mixed["limited"]
    assert mixed["routes"].steps.tolist() == [1, 2]
    assert mixed["competition"].exact_match.all()
    first, last = mixed["steps"].query("route == 2").to_dict("records")
    assert first["product"] == last["inputs"][0] == "CCC(=O)CC"
    assert len(set(last["carbon_portions"].values())) == 6


@pytest.mark.parametrize("field", ["stock_slots", "ether_oxygen_stock", "carbon_portions", "depends_on"])
def test_stale_composition_fails_even_with_intact_steps(mixed, field):
    frame = mixed["steps"].query("route == 2")
    rows = deepcopy(frame.to_dict("records"))
    first, last = rows
    if field == "stock_slots":
        last[field] = (None, first[field][1], last[field][2])
    elif field == "ether_oxygen_stock":
        last[field] = ()
    elif field == "carbon_portions":
        last[field][0] = (0, 100)
    else:
        last[field] = ()
    assert not _competition(type(frame)(rows)).exact_match.any()
    with pytest.raises(ValueError, match="Inconsistent"):
        _from_route(rows)
