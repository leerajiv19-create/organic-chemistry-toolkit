"""Check carbon sources and enolate scope independently of the textbook files."""

from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


def atoms(*structures):
    return Counter(a.GetAtomicNum() for s in structures
                   for a in Chem.AddHs(Chem.MolFromSmiles(s)).GetAtoms())


def plan(target, stock, steps, **options):
    return kit.plan_retrosynthesis(target, stock, max_steps=steps, forward_depth=0,
                                   carbon_stock=True, show=False, **options)


def test_prune_impossible_sources_but_keep_temporary_silyl_carbons():
    impossible = plan("CCCCCCCO", ["C"], 2)
    assert not impossible["found"] and impossible["carbon_pruned"] and impossible["expanded"] == 1
    assert plan("CCC#N", ["CCO"], 2)["carbon_pruned"]
    start = "O=C1CCCCC1"
    result = plan("O=C1C=CCCC1", [start], 2)
    first, end = result["steps"].iloc[:2].itertuples()
    assert first.reaction == "cyclic silyl enol ether formation"
    assert sum(ref[0] == "template" for ref in first.route_origins.values()) == 3
    assert end.reaction == "Saegusa-Ito oxidation"
    assert {ref[1] for ref in end.route_origins.values()} == {start}
    assert len(end.route_origins) == 6


def test_exact_halide_and_repeated_use_in_diketone_route():
    target = "CC1(C)C(=O)CCCC1=O"
    keto_ester = "CC(=O)CCCC(=O)OC"
    route = plan(target, [keto_ester, "CI"], 3)
    first, second, third = route["steps"].iloc[:3].itertuples()
    assert first.coproducts == ("CO",) and atoms(keto_ester) == atoms(first.product, "CO")
    assert second.inputs[1] == third.inputs[1] == "CI"
    assert second.selectivity == third.selectivity == "major"
    assert sum(r[1] == "CI" for r in third.route_origins.values()) == 2
    assert not plan(target, [keto_ester, "CCBr"], 3)["found"]


def test_dicarbonyl_site_preference_is_conditional():
    start = "CCOC(=O)C1CCCC1=O"
    expected = Chem.CanonSmiles("CCOC(=O)C1(CCC)CCCC1=O")
    for draw in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 8, randomSeed=73):
        r = kit.reaction_outcomes(draw, "enolate alkylation", "CCCBr", explain=True)
        assert r["major_outcomes"] == [(expected,)] and len(r["outcomes"]) == 2
        assert all("both carbonyls" in row["why"]["site_explanation"] for row in r["ranked_outcomes"])
    for other in ("CC(=O)CCC(C)=O", "CC(=O)CC(=O)CCO", "CC(=O)C(C)(C)C(=O)CCC"):
        assert not kit.reaction_outcomes(other, "enolate alkylation", "CI")["major_outcomes"]


def test_decarboxylation_erases_only_the_enolized_configuration():
    name = "cyclic ethyl beta-keto ester hydrolysis and decarboxylation"
    for tag in ("@", "@@"):
        start = f"CCOC(=O)[C{tag}]1(CCC)C[C@H](C)CC1=O"
        (group,) = kit.reaction_outcomes(start, name)["outcomes"]
        assert set(group) == {Chem.CanonSmiles("CCCC1C[C@H](C)CC1=O"), "CCO", "O=C=O"}
        assert atoms(start, "O") == atoms(*group)


@pytest.mark.parametrize("partner,op,expected", [
    ("CCOC=O", "formylation", "O=CC1CCCC1=O"),
    ("CCOC(=O)CCC", "acylation", "CCCC(=O)C1CCCC1=O"),
])
def test_ester_acyl_carbon_survives_but_ethoxy_carbons_leave(partner, op, expected):
    start = "O=C1CCCC1"
    reaction = "cyclic ketone alpha " + op
    (group,) = kit.reaction_outcomes(start, reaction, partner)["outcomes"]
    assert set(group) == {expected, "CCO"} and atoms(*group) == atoms(start, partner)
    step = plan(expected, [start, partner], 1)["steps"].iloc[0]
    assert step.reaction == reaction
    source = Chem.CanonSmiles(partner)
    assert sum(ref[1] == source for ref in step.route_origins.values()) == (1 if op == "formylation" else 4)


def test_fused_michael_conserves_both_ketones():
    start = "CC=CC(=O)CC1CCCC(=O)C1"
    name = "fused intramolecular Michael addition"
    (product,), = kit.reaction_outcomes(start, name)["outcomes"]
    assert product == Chem.CanonSmiles("O=C1CCCC2CC(=O)CC(C)C12")
    assert atoms(start) == atoms(product)
    assert "@" not in product


@pytest.mark.parametrize("start,reaction,partner", [
    ("CCOC(=O)CCCCC(=O)OC", "diethyl Dieckmann 5-membered closure", None),
    ("CC(=O)CCCC(=O)OCC", "keto ester Claisen 6-membered closure", None),
    ("O=C1C(C)(C)CCCC1(C)C", "cyclic ketone alpha formylation", "CCOC=O"),
    ("O=C1CCCCC1", "cyclic ketone alpha acylation", "CCCC(=O)Cl"),
    ("O=C1CCC(O)CC1", "cyclic silyl enol ether formation", None),
    ("C[Si](C)(C)OC1=CC(C)(C)CCC1", "Saegusa-Ito oxidation", None),
    ("CC=CCC(=O)CC1CCCC(=O)C1", "fused intramolecular Michael addition", None),
])
def test_wrong_handles_or_missing_hydrogen(start, reaction, partner):
    assert not kit.reaction_outcomes(start, reaction, partner)["outcomes"]


@pytest.mark.parametrize("donor,reaction,partner,major", [
    ("O=C1CC(=O)CC1", "ketone alpha methylation", None, "CC1C(=O)CCC1=O"),
    ("CC(=O)CC(=O)OCC", "Michael addition", "C=CC(=O)OCC", "CCOC(=O)CCC(C(C)=O)C(=O)OCC"),
])
def test_stabilized_enolate_preference_preserves_other_sites(donor, reaction, partner, major):
    result = kit.reaction_outcomes(donor, reaction, partner, explain=True)
    assert result["major_outcomes"] == [(major,)] and len(result["outcomes"]) == 2
    assert all("both carbonyls" in row["why"]["site_explanation"] for row in result["ranked_outcomes"])
    assert not kit.reaction_outcomes("CCC(=O)C", reaction, partner)["major_outcomes"]
