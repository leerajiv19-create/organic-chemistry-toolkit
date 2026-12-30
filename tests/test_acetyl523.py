import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._hydroxy_acid523 import _ACETYL


DONOR = "CC(=O)OC(C)=O"


@pytest.mark.parametrize("tag", ["@", "@@", ""])
def test_alpha_alcohol_retains_spatial_arrangement_and_oxygen(tag):
    feed = f"C[C{tag}H]([18OH])C(=O)O"
    goal = Chem.CanonSmiles(f"C[C{tag}H]([18O]C(C)=O)C(=O)O")
    report = octk.reaction_outcomes(feed, _ACETYL, DONOR)
    assert report["outcomes"] == [tuple(sorted((goal, "CC(=O)O")))]
    assert not report["major_outcomes"]
    assert any(row["forward_reaction"] == _ACETYL and row["forward_status"] == "exact_match"
               and set(row["precursors"]) == {Chem.CanonSmiles(feed), DONOR}
               for row in octk.retrosynthesis(goal, return_details=True))


def test_donor_orientation_and_acid_oxygen():
    report = octk.reaction_outcomes("OCC(=O)[18OH]", _ACETYL, "C[13C](=O)[17O]C(C)=O")
    assert set(report["outcomes"]) == {tuple(sorted(map(Chem.CanonSmiles, pair))) for pair in (
        ("C[13C](=O)OCC(=O)[18OH]", "CC(=O)[17OH]"),
        ("CC(=O)OCC(=O)[18OH]", "C[13C](=O)[17OH]"))}


@pytest.mark.parametrize("feed", [
    "OCCC(=O)O", "CC(O)C(=O)OC", "CC(O)C(=O)[O-]", "CC(C)(O)C(=O)O",
    "O=C(O)C(O)C(=O)O", "NCC(O)C(=O)O", "SCC(O)C(=O)O", "OCC(O)C(=O)O",
    "OC(O)C(=O)O", "NC(=O)CC(O)C(=O)O", "O=C(Cl)CC(O)C(=O)O",
])
def test_competition_or_wrong_spacing(feed):
    assert not octk.reaction_outcomes(feed, _ACETYL, DONOR)["outcomes"]


def test_prepare_carbamate_then_acetate():
    feeds = ["C[C@@H](N)[C@H](O)C(=O)O", "O=C(Cl)OCc1ccccc1", DONOR]
    target = "C[C@@H](NC(=O)OCc1ccccc1)[C@H](OC(C)=O)C(=O)O"
    plan = octk.plan_retrosynthesis(target, feeds, stock_only=True, carbon_stock=True,
        strict_stereo=True, first_match=True, review_competition=True,
        max_nodes=30, max_steps=2, forward_depth=1, show=False)
    assert plan["found"]
    protect, acetylate = plan["steps"].itertuples()
    assert protect.product in acetylate.inputs and acetylate.reaction == _ACETYL
    assert {v[1] for v in acetylate.route_origins.values()} == set(map(Chem.CanonSmiles, feeds))
