import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _phenol507 as p


def test_three_distinct_sites_and_retained_isotopes():
    feed = "Oc1cc(C)ccc1"
    donor = "Cl[13CH](Cl)Cl"
    outcome = octk.reaction_outcomes(feed, p._INSTALL, donor)
    assert not outcome["major_outcomes"]
    assert len(outcome["outcomes"]) == 3
    for group in outcome["outcomes"]:
        product, = [s for s in group if s != "Cl"]
        result = octk.reaction_outcomes(product, p._RELEASE, "[18OH2]")
        products, = result["outcomes"]
        assert products.count("Cl") == 2
        goal, = [s for s in products if s != "Cl"]
        assert Chem.MolFromSmiles(goal).HasSubstructMatch(Chem.MolFromSmarts("[13CH]=[18O]"))
        route = octk.plan_retrosynthesis(goal, [feed, donor, "[18OH2]"], max_steps=2,
            stock_only=True, carbon_stock=True, forward_depth=0, review_competition=True,
            strict_stereo=True, final_reaction=p._RELEASE, first_match=True, show=False)
        install, release = route["steps"].itertuples()
        assert install.reaction == p._INSTALL and len(install.other_products) == 2
        assert install.product in release.inputs and release.coproducts == ("Cl", "Cl")
        assert {ref[1] for ref in release.route_origins.values()} == set(map(Chem.CanonSmiles, [feed, donor]))


@pytest.mark.parametrize("feed,donor", [
    ("COc1ccccc1", "ClC(Cl)Cl"), ("Oc1ccccc1", "ClCCl"),
    ("Oc1ccccc1", "ClC(Cl)(Cl)Cl"), ("Oc1ccc(O)cc1", "ClC(Cl)Cl"),
    ("C=Cc1ccc(O)cc1", "ClC(Cl)Cl"), ("Oc1c(C)cc(C)cc1C", "ClC(Cl)Cl")])
def test_unavailable_site_or_wrong_partner(feed, donor):
    assert not octk.reaction_outcomes(feed, p._INSTALL, donor)["outcomes"]
