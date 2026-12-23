"""Isolated graph, inventory and stock checks for paired condensations."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from organic_chemistry_toolkit import _paired_condensation as routes


def _canon(*strings):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in strings)


def _inventory(mols):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for m in mols for a in Chem.AddHs(m).GetAtoms())


def _run(rule, *strings):
    rx = ReactionFromSmarts(rule)
    assert rx.Validate() == (0, 0)
    feeds = tuple(map(Chem.MolFromSmiles, strings))
    for row in rx.RunReactants(feeds):
        for m in row:
            Chem.SanitizeMol(m)
            assert not any(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        if len(feeds) == 2:
            assert _inventory(feeds) == _inventory(row)
        yield tuple(map(Chem.MolToSmiles, row))


def _products(*feeds):
    mols = tuple(map(Chem.MolFromSmiles, feeds))
    guards = routes._restrictions()
    return {(main, *sorted(waters))
            for name, forward, *_ in routes._families()
            if not any(m.HasSubstructMatch(Chem.MolFromSmarts(p))
                       for p in guards[name].values() for m in mols)
            for main, *waters in _run(forward, *feeds)}


def _reverse(target):
    return {row for _, _, reverse, *_ in routes._families()
            for row in _run(reverse, target)}


def test_registry_and_examples():
    assert tuple(r[0] for r in routes._families()) == routes._STEPS
    assert set(routes._restrictions()) == set(routes._STEPS)
    for _, forward, reverse, _, feeds, products in routes._families():
        assert set(_run(forward, *feeds)) == {_canon(*products)}
        assert _products(*feeds) == {_canon(*products)}
        assert set(_run(reverse, products[0])) == {_canon(*feeds)}


@pytest.mark.parametrize("partner, rings", [
    ("O=CC=O", ("c1cnc2ccccc2n1",)),
    ("CC(=O)C=O", ("Cc1cnc2ccccc2n1",)),
    ("O=CO", ("c1nc2ccccc2[nH]1",)),
    ("O=C(O)c1ccccc1", ("c1ccccc1-c1nc2ccccc2[nH]1",)),
    ("C[C@H](F)C(=O)C(=O)c1ccccc1", ("C[C@H](F)c1nc2ccccc2nc1-c1ccccc1",)),
])
def test_symmetric_donor_and_exact_feeds(partner, rings):
    feeds = partner, "Nc1ccccc1N"
    assert _products(*feeds) == {_canon(r, "O", "O") for r in rings}
    for ring in rings:
        assert _reverse(ring) == {_canon(*feeds)}


@pytest.mark.parametrize("partner, recovered, rings", [
    ("[18O]=[13CH]C(=[17O])C", "O=[13CH]C(=O)C",
     ("[15n]1c2cc(F)ccc2n[13cH]c1C", "[15n]1c2cc(F)ccc2nc(C)[13cH]1")),
    ("[18O]=[13C]([17OH])CC", "O=[13C](O)CC",
     ("[15nH]1c2cc(F)ccc2n[13c]1CC", "[15n]1c2cc(F)ccc2[nH][13c]1CC")),
])
def test_orientation_or_tautomer_and_oxygen_destinations(partner, recovered, rings):
    donor = "[15NH2]c1cc(F)ccc1N"
    assert _products(partner, donor) == {_canon(r, "[17OH2]", "[18OH2]") for r in rings}
    for ring in rings:
        assert _reverse(ring) == {_canon(recovered, donor)}
        assert _canon(ring, "O", "O") in _products(recovered, donor)


@pytest.mark.parametrize("partner", [
    "CC=O", "CC(=O)CC(C)=O", "COC(=O)C=O", "NC(=O)C(C)=O", "O=C1C(=O)CCCC1",
    "O=C(O)C(=O)O", "CC(=O)OC", "CC(=O)Cl", "CC(=O)[O-]", "OC(=O)O",
    "O=CC(=O)C=O", "CC(=O)CC(=O)O", "NCC(=O)O", "Nc1ccc(C(=O)O)cc1",
])
def test_wrong_acceptor_or_competition(partner):
    assert not _products(partner, "Nc1ccccc1N")


@pytest.mark.parametrize("donor", [
    "Nc1cccc(N)c1", "Nc1ccc(N)cc1", "CNc1ccccc1N", "[NH3+]c1ccccc1N",
    "Nc1cccc(N)c1N", "Nc1cc(C=O)ccc1N", "Nc1cc(CBr)ccc1N", "Nc1cc(S)ccc1N",
])
def test_free_adjacent_pair_required(donor):
    for partner in ("O=CC=O", "CC(=O)O"):
        assert not _products(partner, donor)


@pytest.mark.parametrize("ring", [
    "Clc1cnc2ccccc2n1", "COc1nc2ccccc2[nH]1", "Cn1cnc2ccccc21",
    "c1ccc2ncncc2c1", "c1ccc2nc3ccccc3nc2c1", "c1ncc[nH]1",
])
def test_reverse_rejects_incompatible_scaffolds(ring):
    assert not _reverse(ring)
