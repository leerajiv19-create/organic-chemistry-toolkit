"""Forward-verified azine cuts with competing donor and acceptor sites."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _hetero501 as rules


def plan(goal, *feeds):
    return octk.plan_retrosynthesis(goal, list(feeds), stock_only=True, carbon_stock=True,
                                    strict_stereo=True, max_steps=1, forward_depth=0,
                                    max_nodes=30, first_match=True, review_competition=True,
                                    show=False)


def group(*smiles):
    return tuple(sorted(map(Chem.CanonSmiles, smiles)))


@pytest.mark.parametrize("family", list(rules._families()), ids=lambda f: f[0])
def test_examples_forward_and_retro(family):
    name, _, _, _, feeds, products = family
    result = octk.reaction_outcomes(feeds[0], name, feeds[1], explain=True)
    assert not result["major_outcomes"] and not result["invalid_outcomes"]
    assert set(result["outcomes"]) == {group(*products)}
    assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
               and group(*c["precursors"]) == group(*feeds)
               for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("azine,donor,fragments,other", [
    ("Clc1nccc(F)n1", "CNCCCN", ("NCCCNC", "N(C)CCCN"), "F"),
    ("Clc1nccc(Cl)n1", "Nc1cc[nH]n1", ("Nc2cc[nH]n2", "-n2ccc(N)n2", "-n2nccc2N"), "Cl"),
])
def test_competition_includes_both_axes(azine, donor, fragments, other):
    products = {group(f"c1({f})nccc({other})n1", "Cl") for f in fragments}
    products.update(group(f"Clc1nccc({f})n1", other) for f in fragments)
    for fragment in fragments:
        target = f"c1({fragment})nccc({other})n1"
        step, = plan(target, azine, donor)["steps"].itertuples()
        assert step.check == "exact_match" and step.selectivity == "unranked"
        assert step.coproducts == ("Cl",)
        assert set(step.other_products) == products - {group(target, "Cl")}
        assert len(step.route_origins) == sum(a.GetAtomicNum() == 6 for s in (azine, donor)
                                             for a in Chem.MolFromSmiles(s).GetAtoms())


def test_retained_isotope_stereo_and_labelled_leaving_group():
    azine = "[37Cl]c1ccncc1"
    donor = "CNCC[C@H](C)[15NH2]"
    goal = "CNCC[C@H](C)[15NH]c1ccncc1"
    step, = plan(goal, azine, donor)["steps"].itertuples()
    assert step.check == "exact_match" and step.coproducts == ("[37ClH]",)
    assert step.inputs == tuple(map(Chem.CanonSmiles, (azine, donor)))
    for wrong in (donor.replace("@", "@@"), donor.replace("[15NH2]", "N"), "CNCCCN"):
        assert not plan(goal, azine, wrong)["found"]


def test_fused_aminoazole_keeps_labelled_ring_nitrogens_distinct():
    azine = "Clc1ccccn1"
    donor = "Nc1nc2ccccc2[15nH]1"
    paths = {g for name in rules._AMINOAZOLES
             for g in octk.reaction_outcomes(azine, name, donor)["outcomes"]}
    assert paths == {group("Cl", s) for s in (
        "c1ccnc(Nc2nc3ccccc3[15nH]2)c1",
        "Nc1nc2ccccc2[15n]1-c1ccccn1",
        "Nc1n(-c2ccccn2)c2ccccc2[15n]1",
    )}


@pytest.mark.parametrize("azine,donor", [
    ("Clc1ccccc1", "CNCCCN"), ("Clc1cccnc1", "NCCCN"),
    ("Clc1ccncc1", "CCN"), ("Clc1ccncc1", "NCCN"), ("Clc1ccncc1", "N1CCNCC1"),
    ("Clc1ccncc1", "CC(=O)NCCCN"), ("Clc1ccncc1", "NCCNCCN"),
    ("Clc1ccncc1", "Nc1ccn(C)n1"), ("Clc1ccncc1", "NCc1cc[nH]n1"),
    ("Clc1ccncc1", "NCC[NH2+]C"), ("Clc1ccncc1", "CNCCCN.[Cl-]"),
    ("O=C(Cl)c1ccnc(Cl)c1", "Nc1cc[nH]n1"), ("Clc1ccncc1", "NCC([2H])CN"),
])
def test_scope_and_existing_rules_excluded(azine, donor):
    assert not any(octk.reaction_outcomes(azine, name, donor)["outcomes"]
                   for name in rules._STEPS)
