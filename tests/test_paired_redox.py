import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._paired_redox import _REDUCE, _OXIDIZE
from organic_chemistry_toolkit._phenol_arylation import _STEPS


@pytest.mark.parametrize("dial,diol", [
    ("O=Cc1ccc(C=O)cc1", "OCc1ccc(CO)cc1"),
    ("[18O]=[13CH]C[C@H](F)CC=O", "[18OH][13CH2]C[C@H](F)CCO"),
])
def test_double_redox(dial, diol):
    for name, source, target in ((_REDUCE, dial, diol), (_OXIDIZE, diol, dial)):
        assert octk.reaction_outcomes(source, name)["outcomes"] == [(Chem.CanonSmiles(target),)]
        plan = octk.plan_retrosynthesis(target, [source], max_steps=1, forward_depth=0,
                                       stock_only=True, carbon_stock=True, show=False)
        step, = plan["steps"].itertuples()
        assert step.reaction == name
        assert {ref[1] for ref in step.route_origins.values()} == {Chem.CanonSmiles(source)}


@pytest.mark.parametrize("name,source", [
    (_REDUCE, "CCC=O"), (_REDUCE, "CC=O.CC=O"), (_REDUCE, "O=CCC(C=O)CC=O"),
    (_REDUCE, "O=CCC(=O)CC=O"), (_REDUCE, "O=CCC(OO)CC=O"),
    (_OXIDIZE, "OCCO"), (_OXIDIZE, "OCC(O)CCO"), (_OXIDIZE, "OCC(CO)CO"),
    (_OXIDIZE, "OCCSCCO"), (_OXIDIZE, "OCCNCCO"),
])
def test_extent_and_competition(name, source):
    assert not octk.reaction_outcomes(source, name)["outcomes"]


def test_phenol_oxygen_and_alternative_sites():
    source = "Cc1ccc(Cl)c(Cl)c1"
    partner = "[18OH]c1ccc(CO)cc1"
    result = octk.reaction_outcomes(source, _STEPS[0], partner)
    assert len(result["outcomes"]) == 2
    for group in result["outcomes"]:
        product, = [s for s in group if s != "Cl"]
        assert Chem.MolFromSmiles(product).HasSubstructMatch(Chem.MolFromSmarts("c[18O]c"))
        assert any(x["forward_reaction"] == _STEPS[0] and x["forward_status"] == "exact_match"
                   for x in octk.retrosynthesis(product, return_details=True))


@pytest.mark.parametrize("partner", ["CCO", "Nc1ccccc1O", "Sc1ccccc1O", "Oc1ccc(Br)cc1"])
def test_phenol_scope(partner):
    assert not octk.reaction_outcomes("Clc1ccccc1", _STEPS[0], partner)["outcomes"]
