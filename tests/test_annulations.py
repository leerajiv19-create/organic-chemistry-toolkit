"""Independent net products, isotope origins, alternative sites and reverse feeds."""

from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from organic_chemistry_toolkit import _annulations as routes


def _canon(*smiles):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles)


def _inventory(mols):
    return Counter((a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
                   for m in mols for a in Chem.AddHs(m).GetAtoms())


def _run(rule, *smiles):
    rx = ReactionFromSmarts(rule)
    assert rx.Validate() == (0, 0)
    feeds = tuple(map(Chem.MolFromSmiles, smiles))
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
    return {row for name, rule, *_ in routes._families()
            if not any(m.HasSubstructMatch(Chem.MolFromSmarts(p))
                       for p in guards[name].values() for m in mols)
            for row in _run(rule, *feeds)}


def _reverse(target):
    pairs = {row for _, _, rule, *_ in routes._families() for row in _run(rule, target)}
    for feeds in pairs:
        assert _canon(target)[0] in {p[0] for p in _products(*feeds)}
    return pairs


def test_registry_and_exact_example_replay():
    assert tuple(row[0] for row in routes._families()) == routes._STEPS
    assert set(routes._restrictions()) == set(routes._STEPS)
    for _, forward, reverse, _, feeds, products in routes._families():
        assert set(_run(forward, *feeds)) == {_canon(*products)}
        assert _canon(*products) in _products(*feeds)
        assert set(_run(reverse, products[0])) == {_canon(*feeds)}


def test_aza_nitrile_nitrogens_and_tautomers():
    nitrile = "[15N]#[13C]c1cccnc1"
    donor = "[14NH2][15NH2]"
    products = _products(nitrile + "[81Br]", donor)
    assert products == {
        _canon("[15NH2][13c]1" + ns + "c2ncccc12", "[81BrH]")
        for ns in ("[14n][15nH]", "[15n][14nH]", "[14nH][15n]", "[15nH][14n]")}
    for target, _ in products:
        assert _reverse(target) == {_canon(nitrile + x, donor) for x in ("F", "Cl", "Br")}


def test_competing_ortho_sites():
    assert _products("N#Cc1c(F)cccc1Cl", "NN") == {
        _canon("Nc1" + ns + "c2cccc(" + retained + ")c12", lost)
        for ns in ("n[nH]", "[nH]n") for lost, retained in (("F", "Cl"), ("Cl", "F"))}


def test_aldehyde_and_azine_isotope_origins():
    amine = "[15NH2]c1cccc[14n]1"
    target = "[13cH]1[12cH][14n]2ccccc2[15n]1"
    assert _products("[18O]=[13CH][12CH2][37Cl]", amine) == {
        _canon(target, "[37ClH]", "[18OH2]")}
    assert _reverse(target) == {_canon("O=[13CH][12CH2]" + x, amine)
                                for x in ("Cl", "Br", "I")}


def test_two_azine_sites_and_carbonyl_substituent():
    feeds = ("BrCC(=O)c1ccccc1", "Nc1nc(C)ccn1")
    products = _products(*feeds)
    assert products == {_canon("c1ccccc1-c1cn2" + path + "c2n1", "Br", "O")
                        for path in ("c(C)ccn", "ccc(C)n")}
    for target, *_ in products:
        assert _canon(*feeds) in _reverse(target)


def test_alpha_stereo_consumed_remote_stereo_retained():
    feeds = ("C[C@H](F)C(=O)[C@@H](Br)CC", "Nc1ccccn1")
    target = "C[C@H](F)c1c(CC)n2ccccc2n1"
    assert _products(*feeds) == {_canon(target, "Br", "O")}
    proposals = _reverse(target)
    assert _canon("C[C@H](F)C(=O)C(Br)CC", feeds[1]) in proposals
    assert _canon(*feeds) not in proposals


@pytest.mark.parametrize("target", [
    "CNc1n[nH]c2ccccc12", "Nc1nn(C)c2ccccc12", "Nc1n[nH]cc1",
    "COc1cn2ccccc2n1", "Cc1c(Br)n2ccccc2n1", "Cc1cn2ccccc2c1",
])
def test_reverse_rejects_wrong_substituents_or_ring(target):
    assert not _reverse(target)


@pytest.mark.parametrize("feeds", [
    ("N#Cc1cccc(F)c1", "NN"), ("N#Cc1ccc(Cl)cc1", "NN"),
    ("N#Cc1ccsc1Cl", "NN"), ("N#Cc1ccccc1F", "CNN"),
    ("N#Cc1ccccc1F", "N[NH3+]"), ("N#Cc1ccccc1F", "NO"),
    ("N#Cc1cc(C=O)ccc1Cl", "NN"), ("N#Cc1cc(CBr)ccc1Cl", "NN"),
    ("COC(=O)CBr", "Nc1ccccn1"), ("NC(=O)CBr", "Nc1ccccn1"),
    ("CC(=O)CCBr", "Nc1ccccn1"), ("CC(=O)CF", "Nc1ccccn1"),
    ("CC(=O)C(C)(C)Br", "Nc1ccccn1"), ("CC(=O)C(Br)Cl", "Nc1ccccn1"),
    ("CC(=O)CBr", "Nc1cccnc1"), ("CC(=O)CBr", "CNc1ccccn1"),
    ("CC(=O)CBr", "Nc1cccc[nH+]1"), ("CC(=O)CBr", "Nc1cc[nH]n1"),
    ("CC(=O)CBr", "Nc1cc(N)ccn1"), ("CC(=O)CBr", "Nc1cc(S)ccn1"),
    ("O=CCC(=O)CBr", "Nc1ccccn1"), ("CC(=O)CBr", "Nc1cc(CN)ccn1"),
])
def test_scope_and_competition(feeds):
    assert not _products(*feeds)
