"""Exact donor identity, N/O competition, and aromatic NH controls."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _aryl531 as aryl


def group(*items):
    return tuple(sorted(map(Chem.CanonSmiles, items)))


def check(name, inputs, products):
    r = octk.reaction_outcomes(inputs[0], name, inputs[1], explain=True)
    assert not r["major_outcomes"] and not r["invalid_outcomes"]
    assert r["outcomes"] == [group(*products)]
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and group(*c["precursors"]) == group(*inputs)
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("family", list(aryl._families()), ids=lambda f: f[0])
def test_examples(family):
    name, _, _, _, feeds, products = family
    check(name, feeds, products)


@pytest.mark.parametrize("atom", ["c", "n"])
@pytest.mark.parametrize("x,offset", [("Br", 0), ("I", 2)])
def test_lactam_capture(atom, x, offset):
    ring = "[18O]=c1ccc" + atom + "[15nH]1"
    partner = "C[C@H](F)c1ccc(" + x + ")cc1"
    targets = ("C[C@H](F)c1ccc(-[15n]2" + atom + "cccc2=[18O])cc1",
               "C[C@H](F)c1ccc([18O]c2ccc" + atom + "[15n]2)cc1")
    for i, target in enumerate(targets):
        name = aryl._SITES[offset+i]
        check(name, (partner, ring), (target, x))
        plan = octk.plan_retrosynthesis(target, [partner, ring], max_steps=1, max_nodes=8,
            stock_only=True, carbon_stock=True, first_match=True, review_competition=True,
            final_reaction=name, show=False)
        assert plan["found"] and plan["steps"].iloc[0].selectivity == "unranked"
        rival = group(targets[1-i], x)
        assert rival in plan["steps"].iloc[0].other_products
        assert rival in plan["competition"].iloc[0].condition_alternatives


@pytest.mark.parametrize("partner", ["Clc1ccccc1", "Brc1ccc(I)cc1", "Brc1ccc(Br)cc1",
    "Brc1ccccc1O", "Brc1ccc(CCl)cc1", "Brc1ccc(N)cc1", "BrCc1ccccc1", "Brc1ccco1"])
def test_wrong_or_competing_handle(partner):
    for name in aryl._SITES:
        assert not octk.reaction_outcomes(partner, name, "O=c1cccc[nH]1")["outcomes"]


@pytest.mark.parametrize("ring", ["O=c1cc[nH]cc1", "Oc1ccccn1", "O=c1ccccn1C",
    "O=c1cc(Br)cc[nH]1", "O=c1[nH]ccc(=O)[nH]1", "c1cc[nH]c1", "O=C1CCCN1"])
def test_wrong_ring_or_tautomer(ring):
    for name in (*aryl._SITES[:2], aryl._INDOLE[0]):
        assert not octk.reaction_outcomes("Brc1ccccc1", name, ring)["outcomes"]
