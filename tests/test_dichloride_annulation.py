"""Exact feed recovery, competing aromatic edges and net atom provenance."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from organic_chemistry_toolkit import _dichloride_annulation as routes
from organic_chemistry_toolkit.planning import _syn_outcome_trace, reaction_outcomes


def _canon(*smiles):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles)


def _run(rule, *feeds):
    rxn = ReactionFromSmarts(rule)
    assert rxn.Validate() == (0, 0)
    mols = tuple(map(Chem.MolFromSmiles, feeds))
    for row in rxn.RunReactants(mols):
        for mol in row:
            Chem.SanitizeMol(mol)
        if len(feeds) == 2:
            trace = _syn_outcome_trace(mols, row)
            assert trace["available"]
            assert not (trace["new_atoms"] or trace["omitted_atoms"] or trace["changed_bonds"])
            assert len(trace["formed_bonds"]) == len(trace["broken_bonds"]) == 2
            assert len(trace["atom_changes"]) == 4
        yield tuple(map(Chem.MolToSmiles, row))


def test_balanced_examples_and_ring_specific_cuts():
    assert tuple(row[0] for row in routes._families()) == routes._STEPS
    assert set(routes._restrictions()) == set(routes._STEPS)
    for name, forward, reverse, _, feeds, products in routes._families():
        assert set(_run(forward, *feeds)) == {_canon(*products)}
        assert set(_run(reverse, products[0])) == {_canon(*feeds)}
        assert reaction_outcomes(feeds[0], name, feeds[1])["outcomes"] == [_canon(*products)]
        for other, fwd, cut, *_ in routes._families():
            if other != name:
                assert not list(_run(fwd, *feeds))
                assert not list(_run(cut, products[0]))


def test_competing_edges_and_tether_orientations_unranked():
    name, _, reverse, *_ = next(routes._families())
    donor = "CC[C@](Cl)(C)CC(C)(C)Cl"
    result = reaction_outcomes("Cc1ccccc1", name, donor)
    expected = {_canon("CCC1(C)CC(C)(C)c2" + "c" * i + "c(C)" + "c" * (3 - i) + "c21",
                       "Cl", "Cl") for i in range(4)}
    assert len(expected) == 4
    assert set(result["outcomes"]) == expected
    assert {row["label"] for row in result["ranked_outcomes"]} == {"unranked"}
    for target, *_ in expected:
        assert set(_run(reverse, target)) == {_canon("Cc1ccccc1", "CCC(Cl)(C)CC(C)(C)Cl")}


def test_isotopes_and_remote_stereo_survive():
    _, forward, reverse, *_ = tuple(routes._families())[1]
    arene = "[13cH]1c(C)c(C)c(C)c(C)c1"
    donor = "CC[C@H](C)[13C](C)([37Cl])[13CH2]CC(C)(C)[35Cl]"
    chain = "CC[C@H](C)[13C]1(C)[13CH2]CC(C)(C)"
    targets = [chain + left + "2c(C)c(C)c(C)c(C)" + right + "21"
               for left, right in (("[13c]", "c"), ("c", "[13c]"))]
    assert set(_run(forward, arene, donor)) == {
        _canon(t, a, b) for t in targets
        for a, b in (("[37ClH]", "[35ClH]"), ("[35ClH]", "[37ClH]"))}
    for target in targets:
        recovered = donor.replace("[37Cl]", "Cl").replace("[35Cl]", "Cl")
        assert set(_run(reverse, target)) == {_canon(arene, recovered)}


@pytest.mark.parametrize("target", [
    "CC1CC(C)(C)c2ccccc21", "CC1(C)C(C)C(C)(C)c2ccccc21",
    "CC1(C)CC(C)(C)c2ccncc21", "CC1(C)CCC(C)(C)c2cc(Cl)ccc21",
])
def test_reverse_requires_two_quaternary_ends_and_simple_fusion(target):
    for _, _, reverse, *_ in routes._families():
        assert not list(_run(reverse, target))


@pytest.mark.parametrize("arene", [
    "Cc1cc(C)cc(C)c1", "c1ccncc1", "c1ccc2ccccc2c1", "O=[N+]([O-])c1ccccc1",
    "Nc1ccccc1", "Clc1ccccc1", "C=Cc1ccccc1", "c1ccccc1.C",
])
def test_requires_simple_arene_and_adjacent_hydrogens(arene):
    for name, _, _, _, feeds, _ in routes._families():
        assert not reaction_outcomes(arene, name, feeds[1])["outcomes"]


@pytest.mark.parametrize("donor", [
    "CC(C)(Cl)C(C)(C)Cl", "CC(C)(Cl)CCCC(C)(C)Cl", "CC(Cl)CC(C)(C)Cl",
    "CC(C)(Br)CC(C)(C)Cl", "CC(C)(O)CC(C)(C)Cl", "CC(C)(Cl)CC(C)(C)CCl",
    "C#CCC(C)(Cl)CC(C)(C)Cl", "ClC1(C)CC(C)(Cl)CC1", "CC(C)(Cl)CC(C)(C)Cl.O",
])
def test_requires_one_acyclic_ditertiary_dichloride(donor):
    for name in routes._STEPS:
        assert not reaction_outcomes("c1ccccc1", name, donor)["outcomes"]
