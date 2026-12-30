"""Validate both capture sites, retained labels and the exact halide."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aryl_sulfur505 as a


def group(product):
    return tuple(sorted((Chem.CanonSmiles(product), "I")))


@pytest.mark.parametrize("feed,products", [
    ("Cc1ccc([34SH])cc1", ["Cc1ccc([34S]c2ccc(F)cc2)cc1"]),
    ("[15NH2]c1cccc([34SH])c1",
     ["[15NH2]c1cccc([34S]c2ccc(F)cc2)c1", "Fc1ccc([15NH]c2cccc([34SH])c2)cc1"]),
])
def test_iodide_capture(feed, products):
    iodide = "Fc1ccc(I)cc1"
    rule = a._MIXED if len(products) == 2 else a._THIOL
    report = octk.reaction_outcomes(iodide, rule, feed, explain=True)
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == set(map(group, products))
    for product in products:
        plan = octk.plan_retrosynthesis(product, [iodide, feed], final_reaction=rule,
            stock_only=True, carbon_stock=True, forward_depth=0, review_competition=True,
            max_steps=1, first_match=True, show=False)
        step, = plan["steps"].itertuples()
        assert step.check == "exact_match" and step.coproducts == ("I",)
        assert set(step.other_products) == set(map(group, products)) - {group(product)}
        assert {ref[1] for ref in step.route_origins.values()} == set(map(Chem.CanonSmiles, (iodide, feed)))


@pytest.mark.parametrize("aryl,feed", [
    ("Brc1ccccc1", "Sc1ccccc1"), ("Ic1ccccc1", "CCS"), ("Ic1ccccc1", "Sc1ccc(S)cc1"),
    ("Ic1ccc(I)cc1", "Nc1cccc(S)c1"), ("Ic1ccc(N)cc1", "Sc1ccccc1"),
    ("Ic1ccccc1", "Nc1cc(N)cc(S)c1"), ("Ic1ccccc1", "Nc1ccc(S)c(O)c1"),
    ("Ic1ccccc1", "Oc1ccc(S)c(N)c1"), ("Ic1ccccc1", "Nc1ccc(SS)cc1"),
])
def test_unsupported_couplings(aryl, feed):
    for rule in a._STEPS:
        assert not octk.reaction_outcomes(aryl, rule, feed)["outcomes"]
