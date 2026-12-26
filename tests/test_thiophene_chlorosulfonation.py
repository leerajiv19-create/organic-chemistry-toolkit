"""Position, donor and order checks for thiophene sulfonyl chlorides."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._advanced_families import _CHLOROSULFONATION as RULE


ACID = "O=S(=O)(O)Cl"
TARGET = "CCC(=O)Nc1sc(S(=O)(=O)Cl)cc1C"
OTHER = "CCC(=O)Nc1scc(S(=O)(=O)Cl)c1C"
STOCK = ["CCC(=O)Cl", "Cc1ccsc1N", ACID]


@pytest.mark.parametrize("feed,count", [
    ("c1ccsc1", 2), ("Cc1cccs1", 3), ("Cc1ccc(C)s1", 1),
    ("Cc1c(C)c(C)c(C)s1", 0), ("CCc1ccc(C)s1", 2),
    ("CNC(=O)c1cccs1", 3), ("CCC(=O)Nc1sccc1C", 2),
])
def test_distinct_ring_sites_and_reverse_replay(feed, count):
    report = octk.reaction_outcomes(feed, RULE, ACID)
    groups = report["outcomes"]
    assert len(set(groups)) == len(groups) == count
    assert not report["major_outcomes"]
    for group in groups:
        assert "O" in group
        cuts = octk.retrosynthesis(max(group, key=len), return_details=True)
        assert any(c["forward_reaction"] == RULE and c["forward_status"] == "exact_match"
                   and set(c["precursors"]) == {Chem.CanonSmiles(feed), ACID} for c in cuts)


@pytest.mark.parametrize("feed", [
    "c1ccccc1", "c1ccoc1", "c1cc[nH]c1", "c1ccc2sccc2c1", "c1ccsc1-c1ccccc1",
    "c1ccsc1-c1cccs1", "Nc1cccs1", "OCCc1cccs1", "C=Cc1cccs1", "C#Cc1cccs1",
    "COc1cccs1", "CSc1cccs1", "O=S(=O)(Cl)c1cccs1", "C[NH2+]Cc1cccs1",
])
def test_unsupported_rings_and_competing_groups(feed):
    assert not octk.reaction_outcomes(feed, RULE, ACID)["outcomes"]


@pytest.mark.parametrize("donor", [
    "O=S(=O)(Cl)Cl", "O=S(Cl)Cl", "O=S(=O)(O)O", "O=S(=O)(O)Br",
    "COS(=O)(=O)Cl", "O=S(=O)([O-])Cl", ACID + ".O", "Cl",
])
def test_exact_acid_required(donor):
    assert not octk.reaction_outcomes("Cc1cccs1", RULE, donor)["outcomes"]


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_separate_sulfur_origins_and_remote_configuration(tag):
    side = f"C[C{tag}H](F)"
    substrate = side + "c1ccc[33s]1"
    reagent = "[17OH][34S](=[18O])(=O)[37Cl]"
    unit = "[34S](=O)(=[18O])[37Cl]"
    expected = {Chem.CanonSmiles(side + ring.format(unit)) for ring in (
        "c1ccc({})[33s]1", "c1cc({})c[33s]1", "c1c({})cc[33s]1",
    )}
    groups = octk.reaction_outcomes(substrate, RULE, reagent)["outcomes"]
    assert set(groups) == {tuple(sorted((p, "[17OH2]"))) for p in expected}
    for product in expected:
        cuts = octk.retrosynthesis(product, return_details=True)
        # The discarded hydroxyl isotope cannot be inferred from the target.
        assert any(c["forward_reaction"] == RULE and c["forward_status"] == "exact_match"
                   and set(c["precursors"]) == {Chem.CanonSmiles(substrate), Chem.CanonSmiles("O" + unit)}
                   for c in cuts)


def plan(stock, **kwargs):
    return octk.plan_retrosynthesis(
        TARGET, stock, max_nodes=30, max_steps=2, stock_only=True, first_match=True,
        carbon_stock=True, review_competition=True, show=False, **kwargs)


@pytest.mark.parametrize("mode", ["guided", "hybrid"])
@pytest.mark.parametrize("depth", [0, 1])
def test_acylation_precedes_substitution(mode, depth):
    route = plan(STOCK, search=mode, forward_depth=depth)
    first, last = route["steps"].itertuples()
    assert first.reaction == "acid chloride aminolysis"
    assert last.reaction == RULE and last.inputs == (first.product, ACID)
    assert last.product == TARGET and last.coproducts == ("O",)
    assert last.selectivity == "unranked" and last.other_products == ((OTHER, "O"),)
    assert route["competition"].iloc[-1].alternative_sets == last.other_products
    assert Counter(x[1] for x in last.route_origins.values()) == {STOCK[0]: 3, STOCK[1]: 5}


def test_carbon_closure_alone_cannot_supply_sulfonyl_chloride():
    assert not plan(STOCK[:2])["found"]
    assert not plan(STOCK[:2] + ["O=S(=O)(O)O", "Cl"])["found"]
    assert not plan(STOCK, exclude=[RULE])["found"]
