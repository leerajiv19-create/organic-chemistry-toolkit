"""Transfer through two ambident steps; inspect the whole competing tuples."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _snar469 as t
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("side", ["CC", "C[C@H](C)", "C[C@@H](C)"])
@pytest.mark.parametrize("acceptor", ["N#C", "CS(=O)(=O)"])
@pytest.mark.parametrize("alkyl", ["C", "CC"])
def test_transfer_sites_and_stereochemistry(side, acceptor, alkyl):
    ring = acceptor + "c1ccc({})cc1"
    sulfonyl = "S(=O)(=O)" + alkyl
    stock = [ring.format("F"), "N" + side + "[18OH]", "Cl" + sulfonyl]
    goal = ring.format("N" + side + "[18O]" + sulfonyl)
    plan = octk.plan_retrosynthesis(goal, stock, max_steps=2, max_nodes=30,
        stock_only=True, carbon_stock=True, review_competition=True, first_match=True, show=False)
    first, last = plan["steps"].itertuples()
    assert (first.reaction, last.reaction) == (t._ARYL[0], t._O_TRANSFER)
    assert first.selectivity == last.selectivity == "unranked"
    rival = Chem.CanonSmiles(ring.format("N(" + sulfonyl + ")" + side + "[18OH]"))
    assert list(map(Counter, last.other_products)) == [Counter((rival, "Cl"))]
    assert len(first.other_products) == 1 and "F" in first.other_products[0]
    assert all(not a.GetNumRadicalElectrons() for group in (*first.other_products, *last.other_products)
               for s in group for a in Chem.MolFromSmiles(s).GetAtoms())
    assert {v[1] for v in last.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


@pytest.mark.parametrize("donor", ["Oc1ccc(N)cc1", "NCC(=O)O", "NCC(O)CO", "NCCOS(C)(=O)=O"])
def test_do_not_assume_an_ordinary_amino_alcohol(donor):
    for name in (t._ARYL[0], t._O_ATTACK):
        assert not octk.reaction_outcomes("N#Cc1ccc(F)cc1", name, donor)["outcomes"]


def test_implicit_tosylation_cannot_skip_free_amine_competition():
    assert not _step(("NCCO",), "alcohol tosylation", Chem.CanonSmiles("NCCOS(=O)(=O)c1ccc(C)cc1"), "")
