"""Mixed amine competition and stock identity across both inverse cuts."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _amines494 as a


@pytest.mark.parametrize("feed,primary,secondary", [
    ("C[15NH][C@H](C)c1ccc([15NH2])cc1",
     "C[15NH][C@H](C)c1ccc([15NH]C(=O)OC(C)(C)C)cc1",
     "C[15N](C(=O)OC(C)(C)C)[C@H](C)c1ccc([15NH2])cc1"),
    ("NCCC1CCNC1", "CC(C)(C)OC(=O)NCCC1CCNC1", "NCCC1CCN(C(=O)OC(C)(C)C)C1"),
])
def test_both_nitrogens_remain_candidates(feed, primary, secondary):
    report = octk.reaction_outcomes(feed, a._SECONDARY, a._DONOR, explain=True)
    assert not report["major_outcomes"]
    expected = {tuple(sorted(map(Chem.CanonSmiles, (goal, "O=C=O", "CC(C)(C)O"))))
                for goal in (primary, secondary)}
    assert set(report["outcomes"]) == expected
    for goal in (primary, secondary):
        result = octk.plan_retrosynthesis(goal, [feed, a._DONOR], max_steps=1,
            forward_depth=0, stock_only=True, carbon_stock=True, review_competition=True,
            final_reaction=a._SECONDARY, show=False)
        step, = result["steps"].itertuples()
        assert step.selectivity == "unranked" and len(step.other_products) == 1
        assert sum(x[1] == a._DONOR for x in step.route_origins.values()) == 5


@pytest.mark.parametrize("feed", ["NCCN", "CNCCNC", "NCCN(C)C", "NCCNC(=O)C",
                                  "NCCNCc1ccc(O)cc1", "CNCC(N)CN", "NCCNCCBr"])
def test_no_unmodelled_third_site_or_wrong_amine_class(feed):
    assert not octk.reaction_outcomes(feed, a._SECONDARY, a._DONOR)["outcomes"]
