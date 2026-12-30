"""Oxidative [3+2] orientation, atom sources and reverse specificity."""

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

from organic_chemistry_toolkit import _isoxazoline489 as rules
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


def test_both_orientations_replayed_as_competitors():
    for name, other in rules._RIVALS.items():
        inputs = ("CC=NO", "C=CC")
        goal, = octk.reaction_outcomes(inputs[0], name, inputs[1])["outcomes"][0]
        step = _step(inputs, name, goal, "competition")
        assert step["selectivity"] == "unranked"
        assert list(step["other_products"]) == octk.reaction_outcomes(inputs[0], other, inputs[1])["outcomes"]


def test_prepare_oxime_then_trace_either_ring_without_inventing_a_face():
    def plan(target, rule):
        return octk.plan_retrosynthesis(
            target, ["CC=O", "NO", "C=CC"], final_reaction=rule, stock_only=True,
            carbon_stock=True, first_match=True, strict_stereo=True, review_competition=True,
            max_steps=2, max_nodes=30, forward_depth=1, show=False)

    targets = ("CC1=NOC(C)C1", "CC1=NOCC1C")
    for rule, target, other in zip(rules._STEPS, targets, reversed(targets)):
        oxime, ring = plan(target, rule)["steps"].itertuples()
        assert ring.inputs == (oxime.product, "C=CC")
        assert ring.other_products == ((other,),)
        assert sorted(src for _, src, _ in ring.route_origins.values()) == ["C=CC"] * 3 + ["CC=O"] * 2
    assert not plan("CC1=NO[C@H](C)C1", rules._STEPS[0])["found"]


def test_enone_oxygen_and_carbon_positions():
    goal = Chem.CanonSmiles("CC1=[15N][17O]C(C)(C)[13CH2]1")
    feed = "CC(=[18O])[13CH]=C(C)C"
    report = octk.reaction_outcomes(feed, rules._ENONE, "[15NH2][17OH]")
    assert report["outcomes"] == [tuple(sorted((goal, "[18OH2]")))]
    assert any(r["forward_reaction"] == rules._ENONE and r["forward_status"] == "exact_match"
               and set(r["precursors"]) == {Chem.CanonSmiles(feed.replace("[18O]", "O")), "[15NH2][17OH]"}
               for r in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", [
    "CC=CC=O", "CC=CC(=O)OC", "CC=C(C)C(C)=O", "O=C1C=CCCC1", "CC(=O)C=CC(C)=O",
    "CC(=O)C=CC#N", "CC(=O)CC=C", "CC(=O)C=C", "CC(=O)C=CCOO",
])
def test_enone_scope(feed):
    assert not octk.reaction_outcomes(feed, rules._ENONE, "NO")["outcomes"]


FAMILIES = {name: (rdChemReactions.ReactionFromSmarts(forward),
                   rdChemReactions.ReactionFromSmarts(reverse))
            for name, forward, reverse, *_ in rules._families()}


def _run(name, feeds, reverse=False):
    mols = tuple(map(Chem.MolFromSmiles, feeds))
    if not reverse and any(mol.HasSubstructMatch(Chem.MolFromSmarts(query))
                           for query in rules._restrictions()[name].values() for mol in mols):
        return set()
    groups = set()
    for products in FAMILIES[name][reverse].RunReactants(mols):
        for product in products:
            Chem.SanitizeMol(product)
        origins = [(atom.GetIntProp("react_idx"), atom.GetIntProp("react_atom_idx"))
                   for mol in products for atom in mol.GetAtoms()]
        assert sorted(origins) == [(i, j) for i, mol in enumerate(mols)
                                   for j in range(mol.GetNumAtoms())]
        groups.add(tuple(map(Chem.MolToSmiles, products)))
    return groups


@pytest.mark.parametrize("feeds,products", [
    (("CC=NO", "C=CC"), ("CC1=NOC(C)C1", "CC1=NOCC1C")),
    (("ON=Cc1ccccc1", "C=CC(=O)OC"),
     ("c1ccccc1C1=NOC(C(=O)OC)C1", "c1ccccc1C1=NOCC1C(=O)OC")),
    (("CCOC(=O)C=NO", "C=C(C)c1ccccc1"),
     ("CCOC(=O)C1=NOC(C)(c2ccccc2)C1", "CCOC(=O)C1=NOCC1(C)c1ccccc1")),
    (("C[13CH]=[15N][18OH]", "[13CH2]=[14CH][C@H](F)C"),
     ("C[13C]1=[15N][18O][14CH]([C@H](F)C)[13CH2]1",
      "C[13C]1=[15N][18O][13CH2][14CH]1[C@H](F)C")),
])
def test_two_competing_exact_cuts(feeds, products):
    first, second = rules._STEPS
    assert rules._RIVALS == {first: second, second: first}
    for name, product in zip(rules._STEPS, products):
        assert _run(name, feeds) == {(Chem.CanonSmiles(product),)}
        assert _run(name, (product,), reverse=True) == {tuple(map(Chem.CanonSmiles, feeds))}
        assert not _run(rules._RIVALS[name], (product,), reverse=True)


@pytest.mark.parametrize("name", rules._STEPS)
def test_oxime_geometry_does_not_assign_a_face(name):
    expected = _run(name, ("CC=NO", "C=CC"))
    for oxime in ("C/C=N/O", "C/C=N\\O"):
        assert _run(name, (oxime, "C=CC")) == expected


@pytest.mark.parametrize("feeds", [
    *((oxime, "C=CC") for oxime in ("CC(C)=NO", "CC=NOC", "C=NO", "CC=N", "CC=O",
                                   "CC=N[O-]", "ON=CCC=NO", "C=CCC=NO", "CC=NO[2H]")),
    *(("CC=NO", alkene) for alkene in ("C=C", "CC=CC", "C1=CCCC1", "CC#C", "C=CC=C",
                                      "C=CC#C", "C=CCN", "C=CS", "C=CCl", "C=CC=O")),
])
def test_unsupported_partners(feeds):
    assert not any(_run(name, feeds) for name in rules._STEPS)


@pytest.mark.parametrize("target", [
    "CC1=NOCC1", "CC1=NOC(C)C1C", "CC1=NOCCC1C", "CC1=NCC(C)O1", "CC1=NOC2CCCC12",
])
def test_wrong_or_fused_ring(target):
    assert not any(_run(name, (target,), reverse=True) for name in rules._STEPS)
