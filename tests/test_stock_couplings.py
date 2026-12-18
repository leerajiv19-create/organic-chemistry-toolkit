import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis


@pytest.mark.parametrize("partner, reaction", [
    ("C[Mg]Cl", "Kumada coupling"), ("C[Zn]Br", "Negishi coupling"),
])
def test_both_stock_handles_replayed(partner, reaction):
    stock = ["Ic1ccccc1", partner]
    result = plan_retrosynthesis("Cc1ccccc1", stock, max_steps=1, carbon_stock=True,
                                 forward_depth=0, review_competition=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == tuple(map(Chem.CanonSmiles, stock))
    assert step.reaction == reaction
    assert result["competition"].exact_match.tolist() == [True]


def test_boronate_route_needs_explicit_diboron():
    aryls = ["COc1ccc(I)cc1", "N#Cc1ccc(Br)cc1"]
    diboron = "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C"
    for stock in (aryls, [*aryls, diboron]):
        result = plan_retrosynthesis(
            "COc1ccc(-c2ccc(C#N)cc2)cc1", stock, max_steps=2, carbon_stock=True,
            forward_depth=0, show=False, review_competition=True,
        )
        review = result["competition"]
        assert ("Miyaura borylation" in set(review.reaction)) == (diboron in stock)
        assert review.exact_match.all()


def test_pinacol_suzuki_not_counted_twice():
    plan = plan_retrosynthesis("c1ccccc1-c1ccccc1",
        ["Brc1ccccc1", "CC1(C)OB(c2ccccc2)OC1(C)C"], max_steps=1, carbon_stock=True, show=False)
    assert plan["steps"].reaction.tolist() == ["aryl pinacol boronate Suzuki coupling"]


def test_selectivity_sort_changes_order_without_claiming_preference():
    def compare(prefer):
        return plan_retrosynthesis(
            "CC(C)O", ["C=CC", "C#CC"], max_steps=2, carbon_stock=True, show=False,
            prioritize_selectivity=prefer, review_competition=True,
        )

    shortest, fewer = compare(False), compare(True)
    assert shortest["found"] == fewer["found"]
    assert shortest["routes"].iloc[0].steps == 1
    assert fewer["routes"].iloc[0].competing_steps == 0
    assert fewer["competition"].query("route == 1").preference.tolist() == ["unranked", "unranked"]


def test_trace_surviving_target_bonds_through_oxidation():
    result = plan_retrosynthesis("CCC(=O)CC", ["CCC=O", "CC[Mg]Br"], stock_only=True,
                                 max_steps=2, route_priority="stock carbon", show=False)
    assert set(result["routes"].stock_carbons) == {5}
    assert (((2, 4), 1, "Grignard addition"),) in result["routes"].target_cuts.tolist()
    assert set(result["routes"].outside_stock) == {0}
