"""Independent endpoints for N-aryl 5-aminopyrazole closure."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _KETONITRILE_RING as RULE


@pytest.mark.parametrize("side", ["CC", "C1CCCCC1", "CC[C@H](C)", "CC[C@@H](C)"])
def test_exact_stock_and_reverse_cut(side):
    stock = [side + "C(=O)CC#N", "NNc1ccc(F)cc1"]
    target = Chem.CanonSmiles(side + "c1cc(N)n(-c2ccc(F)cc2)n1")
    result = octk.reaction_outcomes(stock[0], RULE, stock[1])
    assert result["outcomes"] == [tuple(sorted((target, "O")))]
    assert not result["major_outcomes"]
    assert any(row["forward_reaction"] == RULE and row["forward_status"] == "exact_match"
               and row["precursors"] == tuple(sorted(map(Chem.CanonSmiles, stock)))
               for row in octk.retrosynthesis(target, return_details=True))
    route = octk.plan_retrosynthesis(target, stock, max_steps=1, stock_only=True,
                                    carbon_stock=True, first_match=True, show=False)
    step, = route["steps"].itertuples()
    assert step.reaction == RULE and step.product == target
    assert {s for _, s, _ in step.route_origins.values()} == set(map(Chem.CanonSmiles, stock))


def test_water_and_exocyclic_amino_origins():
    result = octk.reaction_outcomes("C[13C](=[18O])C[13C]#[15N]", RULE, "[15NH2]Nc1ccccc1", explain=True)
    product = Chem.CanonSmiles("C[13c]1c[13c]([15NH2])n(-c2ccccc2)[15n]1")
    assert result["outcomes"] == [(product, "[18OH2]")]
    origins, water = result["ranked_outcomes"][0]["why"]["changes"]["product_origins"]
    assert water == [(0, 2)]
    assert {origins[a.GetIdx()] for a in Chem.MolFromSmiles(product).GetAtoms()
            if a.GetAtomicNum() == 7 and a.GetTotalNumHs() == 2} == {(0, 5)}


@pytest.mark.parametrize("ketone,partner", [
    ("CC(=O)CCC#N", "NNc1ccccc1"), ("CC(=O)CC#N", "NN"),
    ("CC(=O)CC#N", "CNNc1ccccc1"), ("CC(=O)CC#N", "NN.Cc1ccccc1"),
    ("O=CCC(=O)CC#N", "NNc1ccccc1"), ("N#CCC(=O)CC#N", "NNc1ccccc1"),
])
def test_wrong_partners_spacing_or_competing_sites(ketone, partner):
    assert not octk.reaction_outcomes(ketone, RULE, partner)["outcomes"]
