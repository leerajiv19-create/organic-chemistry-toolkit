"""Secondary dialkylamine is a distinct coupling partner, not a lactam or aniline."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _secondary502 as family


@pytest.mark.parametrize("name,x,hx", [(family._STEPS[0], "[81Br]", "[81BrH]"),
                                       (family._STEPS[1], "[127I]", "[127IH]")])
@pytest.mark.parametrize("amine,attached", [
    ("C[15NH]CC", "[15N](C)CC"),
    ("C1COCCN1", "N2CCOCC2"),
    ("N1C2CCC1COC2", "N2C3CCC2COC3"),
    ("C[C@H]1CCC[15NH]1", "[15N]2[C@@H](C)CCC2"),
])
def test_retained_ring_and_isotopes(name, x, hx, amine, attached):
    feed = x + "c1ccc(Cl)cc1"
    goal = Chem.CanonSmiles("Clc1ccc(" + attached + ")cc1")
    result = octk.plan_retrosynthesis(
        goal, [feed, amine], final_reaction=name, max_steps=1, forward_depth=0,
        first_match=True, carbon_stock=True, stock_only=True, strict_stereo=True,
        review_competition=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == tuple(map(Chem.CanonSmiles, (feed, amine)))
    assert step.coproducts == (hx,) and step.product == goal
    assert step.check == "exact_match"


@pytest.mark.parametrize("amine", ["CCN", "CN(C)C", "CNc1ccccc1", "O=C1CCCN1", "N1CCNCC1",
                                    "C[NH2+]C", "CNCCO", "CNCCBr", "C1CN1", "CC(=O)NC"])
def test_reject_other_donors(amine):
    assert not octk.reaction_outcomes("Brc1ccccc1", family._STEPS[0], amine)["outcomes"]


def test_two_sites():
    report = octk.reaction_outcomes("Cc1ccc(Br)cc1Br", family._STEPS[0], "CNC", explain=True)
    assert not report["major_outcomes"]
    assert set(report["outcomes"]) == {("Br", Chem.CanonSmiles(s)) for s in
                                       ("Cc1ccc(N(C)C)cc1Br", "Cc1ccc(Br)cc1N(C)C")}
