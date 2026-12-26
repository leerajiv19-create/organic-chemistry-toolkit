import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._aromatic_n453 import _ARYL, _HYDRAZINE


@pytest.mark.parametrize("name,left,right,target", [
    (_ARYL[0], "Brc1ccccn1", "[15NH2]c1ccccc1", "c1ccc([15NH]c2ccccn2)cc1"),
    (_ARYL[1], "Ic1ccccc1", "Cc1ccc(N)cc1", "Cc1ccc(Nc2ccccc2)cc1"),
    (_HYDRAZINE[0], "Fc1nccnc1", "NN", "NNc1nccnc1"),
    (_HYDRAZINE[1], "Clc1ccncc1", "[15NH2][15NH2]", "[15NH2][15NH]c1ccncc1"),
])
def test_exact_pair(name, left, right, target):
    plan = octk.plan_retrosynthesis(target, [left, right], max_steps=1, forward_depth=0,
                                   stock_only=True, carbon_stock=True, show=False)
    step, = (s for s in plan["steps"].itertuples() if s.reaction == name)
    assert set(step.inputs) == set(map(Chem.CanonSmiles, [left, right]))
    carbon_sources = [left, right] if name in _ARYL else [left]
    assert {x[1] for x in step.route_origins.values()} == set(map(Chem.CanonSmiles, carbon_sources))
    outcome = octk.reaction_outcomes(left, name, right, explain=True)["ranked_outcomes"][0]
    index = outcome["products"].index(Chem.CanonSmiles(target))
    assert {slot for slot, _ in outcome["why"]["changes"]["product_origins"][index]} == {0, 1}
    assert any(x["forward_reaction"] == name and x["forward_status"] == "exact_match"
               for x in octk.retrosynthesis(target, return_details=True))


@pytest.mark.parametrize("name,left,right", [
    (_HYDRAZINE[0], "Fc1cccnc1", "NN"), (_HYDRAZINE[1], "Clc1ccccc1", "NN"),
    (_HYDRAZINE[1], "Clc1ccncc1", "CNN"), (_HYDRAZINE[1], "Clc1ccncc1", "N"),
    (_HYDRAZINE[0], "O=Cc1ccnc(F)c1", "NN"), (_HYDRAZINE[1], "N#Cc1ccnc(Cl)c1", "NN"),
    (_ARYL[0], "Brc1ccccc1", "CN"), (_ARYL[0], "Brc1ccccc1", "Nc1ccccc1N"),
    (_ARYL[0], "Brc1ccccc1", "Oc1ccccc1N"), (_ARYL[0], "Brc1ccccc1I", "Nc1ccccc1"),
    (_ARYL[1], "Brc1ccccc1", "Nc1ccccc1"), (_ARYL[1], "Ic1ccccc1", "Nc1ccccc1S"),
])
def test_scope(name, left, right):
    assert not octk.reaction_outcomes(left, name, right)["outcomes"]


def test_alternate_nitrogens_and_ring_sites():
    for source, partner in [("Fc1ccncc1", "[15NH2]N"), ("Fc1cc(F)ccn1", "NN")]:
        result = octk.reaction_outcomes(source, _HYDRAZINE[0], partner)
        assert len(result["outcomes"]) == 2
        assert not result["major_outcomes"]


def test_leaving_chlorine_is_explicit():
    # Unlike the principal-product-only chloroazine rule, this accounts for HX.
    result = octk.reaction_outcomes("[37Cl]c1ccncc1", _HYDRAZINE[1], "NN")
    assert result["outcomes"] == [("NNc1ccncc1", "[37ClH]")]


@pytest.mark.parametrize("source,target", [
    ("O=[N+]([O-])c1ccccc1", "Nc1ccccc1"),
    ("O=[15N+]([O-])c1ccc(N)cc1", "[15NH2]c1ccc(N)cc1"),
])
def test_nitro_nitrogen_survives_reduction(source, target):
    name = "aromatic nitro reduction"
    source, target = map(Chem.CanonSmiles, (source, target))
    result = octk.reaction_outcomes(source, name, explain=True)
    outcome, = result["ranked_outcomes"]
    assert outcome["products"] == (target,)
    refs, = outcome["why"]["changes"]["product_origins"]
    product = Chem.MolFromSmiles(target)
    original = Chem.MolFromSmiles(source)
    index, = original.GetSubstructMatch(Chem.MolFromSmarts("[N+]"))
    retained = product.GetAtomWithIdx(refs.index((0, index)))
    assert retained.GetAtomicNum() == 7 and retained.GetTotalNumHs() == 2
    assert retained.GetIsotope() == original.GetAtomWithIdx(index).GetIsotope()
    assert any(x["forward_reaction"] == name and x["precursors"] == (source,)
               and x["forward_status"] == "exact_match"
               for x in octk.retrosynthesis(target, return_details=True))
