import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _pyridone536 as p


@pytest.mark.parametrize("i,ring", [(0, "c1[15n]ccc(C[C@H](F)C)c1"),
                                    (1, "c1cc[15n]c(C[C@@H](F)C)c1")])
def test_lactam_proton_and_labelled_methyl(i, ring):
    feed = "[13CH3][18O]" + ring
    goal = "[18O]=" + ring.replace("[15n]", "[15nH]")
    report = octk.reaction_outcomes(feed, p._STEPS[i])
    assert report["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, [goal, "[13CH3]Br"])))]
    assert not octk.reaction_outcomes(feed, p._STEPS[1-i])["outcomes"]
    default = Chem.CanonSmiles("C[18O]" + ring)
    assert any(c["precursors"] == (default,) and c["forward_status"] == "exact_match"
               and c["forward_reaction"] == p._STEPS[i]
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["COc1cccnc1", "COc1cccc[n+]1[O-]", "CCOc1ccccn1",
                                  "COc1cccc(OC)n1", "COc1ccc(CO)cn1", "COc1ccc(C(=O)OC)cn1",
                                  "COc1ccc(OC(C)C)cn1", "COc1ccncn1", "COc1ccccc1"])
def test_exclusions(feed):
    for name in p._STEPS:
        assert not octk.reaction_outcomes(feed, name)["outcomes"]


@pytest.mark.parametrize("family", list(p._families()), ids=lambda f: f[0])
def test_workup_endpoint(family):
    name, _, _, _, (feed,), (goal, _) = family
    route = octk.plan_retrosynthesis(goal, [feed], stock_only=True, carbon_stock=True,
        max_steps=1, first_match=True, final_reaction=name, show=False)
    assert route["found"] and route["steps"].iloc[0].coproducts == ("CBr",)
    assert len(route["steps"].iloc[0].route_origins) == 5
