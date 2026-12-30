import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _oxygen517 as o


def plan(goal, feeds, steps, **options):
    return octk.plan_retrosynthesis(goal, feeds, max_steps=steps, max_nodes=30,
        forward_depth=1, stock_only=True, strict_stereo=True, first_match=True,
        carbon_stock=True, review_competition=True, show=False, **options)


def test_two_esters_release_only_allyl():
    out = octk.reaction_outcomes("COC(=O)CC(=O)[18O]C[13CH]=C", o._RELEASE)
    assert out["outcomes"] == [tuple(sorted(map(Chem.CanonSmiles, ("COC(=O)CC(=O)[18OH]", "C[13CH]=C"))))]
    for feed in ("COC(=O)CC(=O)OC", "CC(=O)OCC=CC", "CC(=O)OCC=CBr", "CC(=O)OCCC=C"):
        assert not octk.reaction_outcomes(feed, o._RELEASE)["outcomes"]


@pytest.mark.parametrize("feed", ["OCCC(=O)O", "OCCC(=O)[O-]"])
def test_mixed_anhydride_competition(feed):
    assert not octk.reaction_outcomes(feed, "alcohol acylation with acid chloride", "CCC(=O)Cl")["outcomes"]


def test_benzyl_mask_is_temporary_and_requires_real_donor():
    feeds = ["OCCC(=O)O", "CCC(=O)Cl", "Br[13CH2]c1ccccc1"]
    goal = "CCC(=O)OCCC(=O)O"
    final = "benzyl ester deprotection"
    route = plan(goal, feeds, 3, final_reaction=final)
    first, middle, end = route["steps"].itertuples()
    assert first.reaction == o._BENZYL and first.product in middle.inputs
    assert "[13CH2]" in middle.product and end.inputs == (middle.product,)
    assert {r[1] for r in end.route_origins.values()} == set(map(Chem.CanonSmiles, feeds[:2]))
    assert not plan(goal, feeds[:-1], 3, final_reaction=final)["found"]
    assert not plan(goal, feeds, 2, final_reaction=final)["found"]
    assert not plan(goal, feeds, 3, final_reaction=final, exclude=[o._BENZYL])["found"]


def test_allyl_mask_does_not_supply_nitrile_carbon():
    feeds = ["O=C(O)c1ccnc(Cl)n1", "C=CCBr", "[13CH]#N"]
    goal = "O=C(O)c1ccnc([13C]#N)n1"
    route = plan(goal, feeds, 4, final_reaction=o._RELEASE)
    mask, activate, substitute, release = route["steps"].itertuples()
    assert mask.reaction == o._ALLYL and activate.reaction == "HCN deprotonation"
    assert set(substitute.inputs) == {mask.product, activate.product}
    assert release.inputs == (substitute.product,)
    assert sum(r[1] == "[13CH]#N" for r in release.route_origins.values()) == 1
    assert not plan(goal, feeds, 3, final_reaction=o._RELEASE)["found"]
