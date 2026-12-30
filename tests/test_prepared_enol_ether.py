import json

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _route_view, _scheme_graph


O_CAPTURE = "ketone enolate O-alkylation"
C_CAPTURE = "enolate alkylation"
BASE = "CC[O-].[Na+]"
DONOR = "CC(=O)CC(C)=O"
TARGET = "COC(C)=C(C)C(C)=O"
STOCK = [BASE, "CI", DONOR, "[Na+].[O-]CC", "IC"]


def plan(stock=STOCK, target=TARGET, **options):
    kwargs = dict(max_steps=2, max_nodes=30, top=30, final_reaction=O_CAPTURE,
                  carbon_stock=True, review_competition=True, show=False)
    return octk.plan_retrosynthesis(target, stock, **{**kwargs, **options})


def test_identical_portions_are_not_one_carbon_source():
    result = plan(via="CC(=O)C(C)C(C)=O")
    first, last = result["steps"].to_dict("records")
    json.dumps([first, last], allow_nan=False)
    assert first["stock_slots"] == (2, 1, 0)
    assert last["stock_slots"] == (None, 4, 3)
    assert last["carbon_portions"][0] == (4, 0)
    assert last["carbon_portions"][5] == (1, 0)
    assert len(set(last["carbon_portions"].values())) == 7
    assert set(last["ether_oxygen_stock"]) == {(1, 2, 2), (1, 2, 6)}
    assert result["competition"].status.tolist() == ["reproduced"] * 2
    assert result["competition"].preference.tolist() == ["unranked"] * 2
    assert all(not row.major_sets and row.alternative_sets for row in result["competition"].itertuples())
    assert "stock entry 5" in _route_view._details(last)
    assert "then C capture" in _route_view._replay(first)
    board = json.loads(json.dumps(_scheme_graph._from_route([first, last])))
    _, path = _scheme_graph._solve(board)["answers"][0]
    assert [s.settings["alkoxide"] for s in path] == [BASE, BASE]
    for s in path:
        html = _route_view._replay(dict(inputs=(s.substrate, s.partner), reaction=s.template,
                                       forward_product=s.product, conditions=s.reagent, settings=s.settings))
        assert "data:image/png" in html


@pytest.mark.parametrize("missing", range(5))
def test_missing_portion(missing):
    assert not plan(STOCK[:missing] + STOCK[missing+1:])["found"]


@pytest.mark.parametrize("options", [
    dict(max_steps=1), dict(exclude=C_CAPTURE), dict(exclude=O_CAPTURE), dict(reagents=["PCC"]),
    dict(final_reaction=C_CAPTURE), dict(via="CC(=O)CCC(C)=O"),
])
def test_route_constraints(options):
    assert not plan(**options)["found"]


def test_labelled_arms_and_distinct_salt_orders():
    target = "CC[18O]C(C)=C([13CH3])C(=O)CC"
    stock = ["CCC(=O)CC(=[18O])C", "CCBr", "[13CH3]I", BASE, "C[O-].[K+]"]
    result = plan(stock, target, final_reaction=None)
    assert result["found"] == 2
    ends = result["steps"].query("step == 2")
    assert {s.stock_slots for s in ends.itertuples()} == {(None, 1, 3), (None, 1, 4)}
    for s in ends.itertuples():
        (out, slot, index), = s.ether_oxygen_stock
        assert Chem.MolFromSmiles(s.product).GetAtomWithIdx(out).GetIsotope() == 18
        assert Chem.MolFromSmiles(Chem.CanonSmiles(stock[slot])).GetAtomWithIdx(index).GetIsotope() == 18
    assert not plan(stock, target.replace("[18O]", "O"))["found"]
