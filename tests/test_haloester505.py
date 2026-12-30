"""Use a temporary alcohol portion without assigning its carbons to the target."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._site_competition import _conflict


PHENOL = "COC(=O)c1ccc(O)cc1"
CHLORIDE = "O=C(Cl)CCCBr"
ALCOHOL = "[13CH3]C(C)(C)O"
PREPARED = "[13CH3]C(C)(C)OC(=O)CCCBr"
GOAL = "COC(=O)c1ccc(OCCCC(=O)O)cc1"
ORDER = ("alcohol acylation with acid chloride", "phenol Williamson synthesis", "ester hydrolysis")


def plan(stock, **overrides):
    options = dict(stock_only=True, carbon_stock=True, strict_stereo=True,
                   review_competition=True, max_steps=3, max_nodes=12, forward_depth=1,
                   first_match=True, show=False)
    return octk.plan_retrosynthesis(GOAL, stock, **(options | overrides))


@pytest.mark.parametrize("waypoint", [None, PREPARED])
def test_transient_ester_keeps_exact_alcohol(waypoint):
    result = plan([PHENOL, CHLORIDE, ALCOHOL], via=waypoint)
    steps = list(result["steps"].itertuples())
    assert tuple(s.reaction for s in steps) == ORDER
    first, ether, last = steps
    assert first.product == Chem.CanonSmiles(PREPARED)
    assert first.product in ether.inputs and last.inputs == (ether.product,)
    assert last.coproducts == (Chem.CanonSmiles(ALCOHOL),)
    assert Counter(ref[1] for ref in last.route_origins.values()) == {
        Chem.CanonSmiles(PHENOL): 8, Chem.CanonSmiles(CHLORIDE): 4}


@pytest.mark.parametrize("options", [dict(max_steps=2), *(dict(exclude=[rx]) for rx in ORDER)])
def test_no_unpaid_operation(options):
    # Require the labelled intermediate when testing its preparation cost.
    assert not plan([PHENOL, CHLORIDE, ALCOHOL], via=PREPARED, **options)["found"]


def test_no_unsupplied_ester_arm():
    assert not plan([PHENOL, CHLORIDE], via=PREPARED)["found"]
    assert not plan([PHENOL, CHLORIDE, "CC(C)(C)O"], via=PREPARED)["found"]


def test_longer_homologue_cannot_lose_a_methylene():
    assert not plan([PHENOL, "O=C(Cl)CCCCBr", ALCOHOL])["found"]


@pytest.mark.parametrize("reaction", ["Williamson ether synthesis", ORDER[1]])
@pytest.mark.parametrize("source,blocked", [
    ("O=C(O)CCCCl", True), ("O=C([O-])CCCCI", True),
    ("O=C(O)C[C@H](C)CBr", True), ("COC(=O)CCCBr", False),
    ("CC(C)(C)OC(=O)CCCCBr", False), ("O=C(O)CCBr", False),
    ("O=C(O)CCCCCBr", False),
])
def test_competing_lactonization_requires_free_carboxylate_and_tether(reaction, source, blocked):
    assert _conflict(Chem.MolFromSmiles(source), reaction, "") == blocked


def test_no_unprotected_haloacid_shortcut():
    acid = "O=C(O)CCCBr"
    assert not plan([PHENOL, acid], max_steps=1)["found"]
    assert not plan([PHENOL, CHLORIDE], via=acid)["found"]


def test_aldehyde_route_oxidizes_only_after_displacement():
    reduction, ether, oxidation = plan([PHENOL, CHLORIDE])["steps"].itertuples()
    assert reduction.reaction == "Rosenmund reduction"
    assert reduction.product == Chem.CanonSmiles("O=CCCCBr")
    assert ether.reaction == ORDER[1] and reduction.product in ether.inputs
    assert any("aldol" in note for note in ether.cautions)
    assert oxidation.inputs == (ether.product,)
    assert oxidation.reaction == "aldehyde to carboxylic acid"
    assert Counter(ref[1] for ref in oxidation.route_origins.values()) == {
        Chem.CanonSmiles(PHENOL): 8, Chem.CanonSmiles(CHLORIDE): 4}
