import pytest
from rdkit import Chem

from organic_chemistry_toolkit import (
    plan_retrosynthesis, reaction_outcomes, reaction_registry, retrosynthesis,
)


IMPLICIT = "Gattermann-Koch formylation"
EXPLICIT = "Gattermann-Koch formylation with CO"
BENZENE = "c1ccccc1"
CO = "[C-]#[O+]"


def test_formylation_example_and_inverse():
    info = reaction_registry[EXPLICIT]
    assert info["reactants"] == 2 and info["conditions"] and info["reverse_templates"]
    assert info["restrictions"] == reaction_registry[IMPLICIT]["restrictions"]
    product = "O=Cc1ccccc1"
    report = reaction_outcomes(BENZENE, EXPLICIT, CO)
    assert report["outcomes"] == [(product,)] and not report["invalid_outcomes"]
    assert any(
        row["forward_reaction"] == EXPLICIT and row["forward_status"] == "exact_match"
        and row["precursors"] == tuple(sorted((BENZENE, CO)))
        for row in retrosynthesis(product, return_details=True)
    )


def test_mapped_co_retains_both_isotopes_and_neutralizes_charges():
    report = reaction_outcomes(BENZENE, EXPLICIT, "[18O+]#[13C-]", explain=True)
    row, = report["ranked_outcomes"]
    product, = row["products"]
    assert product == Chem.CanonSmiles("[18O]=[13CH]c1ccccc1")
    changes = row["why"]["changes"]
    assert not changes["new_atoms"] and not changes["omitted_atoms"]
    origins, = changes["product_origins"]
    carbon, oxygen = Chem.MolFromSmiles(product).GetSubstructMatch(Chem.MolFromSmarts("[CH]=O"))
    assert (origins[carbon], origins[oxygen]) == ((1, 1), (1, 0))


@pytest.mark.parametrize("donor", ["CN(C)C=O", "C=O", "O=C=O", "CO", "[C-]#N", CO + ".C"])
def test_other_one_carbon_sources_are_not_co(donor):
    assert not reaction_outcomes(BENZENE, EXPLICIT, donor)["outcomes"]


@pytest.mark.parametrize("arene", [
    "Fc1cc(Cl)ccc1Br", "Clc1ccc(Cl)cc1", "N#Cc1ccccc1", "O=Cc1ccccc1",
    "O=[N+]([O-])c1ccccc1", "COc1ccccc1", "n1ccccc1",
])
@pytest.mark.parametrize("reaction,partners", [(IMPLICIT, ()), (EXPLICIT, (CO,))])
def test_formylation_scope(arene, reaction, partners):
    report = reaction_outcomes(arene, reaction, *partners, explain=True)
    assert not report["outcomes"] and report["blocked_reasons"]


def test_stock_route_needs_exact_co():
    def plan(donor):
        return plan_retrosynthesis(
            "[18O]=[13CH]c1ccccc1", [BENZENE, donor], max_steps=1, forward_depth=0,
            stock_only=True, carbon_stock=True, show=False,
        )

    donor = "[13C-]#[18O+]"
    step, = plan(donor)["steps"].itertuples()
    assert step.reaction == EXPLICIT
    assert list(step.route_origins.values()).count(("starting material", donor, 0)) == 1
    for wrong in ("[13C-]#[O+]", "[C-]#[18O+]", "CN(C)[13CH]=[18O]"):
        assert not plan(wrong)["found"]
