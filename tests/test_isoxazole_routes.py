"""Independent endpoints for ester/nitrile coupling and competing closures."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from organic_chemistry_toolkit import _isoxazole_routes as routes


def _canonical(*inputs):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in inputs)


def _run(rule, *inputs):
    reaction = ReactionFromSmarts(rule)
    assert reaction.Validate() == (0, 0)
    for row in reaction.RunReactants(tuple(map(Chem.MolFromSmiles, inputs))):
        for mol in row:
            Chem.SanitizeMol(mol)
            assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
        yield tuple(map(Chem.MolToSmiles, row))


def _products(*inputs):
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    for name, forward, *_ in routes._families():
        if any(m.HasSubstructMatch(Chem.MolFromSmarts(pattern))
               for pattern in routes._restrictions()[name].values() for m in mols):
            continue
        yield from _run(forward, *inputs)


def test_examples_and_reverse_proposals():
    assert tuple(row[0] for row in routes._families()) == routes._STEPS
    for _, forward, reverse, _, inputs, expected in routes._families():
        assert list(_run(forward, *inputs)) == [_canonical(*expected)]
        assert list(_run(reverse, expected[0])) == [_canonical(*inputs)]


@pytest.mark.parametrize("donor,alpha,ring", [
    ("[13CH3]", "[13CH2]", "[13cH]"),
    ("C[13CH2]", "[13CH](C)", "[13c](C)"),
])
def test_labelled_ethyl_benzoate_to_both_orientations(donor, alpha, ring):
    ester = "CC[18O][13C](=[17O])c1ccccc1"
    ketone = "c1ccccc1[13C](=[17O])" + alpha + "[13C]#[15N]"
    assert list(_products(ester, donor + "[13C]#[15N]")) == [_canonical(ketone, "CC[18OH]")]
    products = set(_products(ketone, "[14NH2][18OH]"))
    scaffold = "c1ccccc1-[13c]2" + ring + "[13c]([15NH2])"
    assert products == {
        _canonical(scaffold + "[18o][14n]2", "[17OH2]"),
        _canonical(scaffold + "[14n][18o]2", "[17OH2]"),
    }
    # Reverse cannot recover the discarded ketone oxygen isotope.
    for product, _ in products:
        assert [pair for _, _, rule, *_ in routes._families()
                for pair in _run(rule, product)] == [
                    _canonical(ketone.replace("[17O]", "O"), "[14NH2][18OH]")]


def test_remote_stereochemistry_and_unspecified_new_center():
    assert list(_products("COC(=O)CC[C@H](F)C", "N#CCc1ccccc1")) == [
        _canonical("N#CC(c1ccccc1)C(=O)CC[C@H](F)C", "CO")]


@pytest.mark.parametrize("inputs", [
    ("COC(C)=O", "CC(C)C#N"), ("COC(C)=O", "N#CCc1ccccc1O"),
    ("COC(C)=O", "N#CCC#N"), ("COC(C)=O", "N#CCCl"),
    ("COC(C)=O", "O=CCC#N"), ("COC(C)=O", "N#CC[2H]"),
    ("CC(=O)O", "CC#N"), ("CC(=O)Cl", "CC#N"), ("O=C1OCCC1", "CC#N"),
    ("COC(=O)CC(=O)OC", "CC#N"), ("C=CC(=O)OC", "CC#N"),
    ("CC(=O)CC#N", "CON"), ("CC(=O)CC#N", "NN"), ("CC(=O)CC#N", "[NH3+]O"),
    ("COC(=O)CC#N", "NO"), ("CC(=O)C(C)(C)C#N", "NO"),
    ("CC(=O)CCC#N", "NO"), ("CC(=O)C(C#N)C#N", "NO"),
    ("CC(=O)CC(=O)CC#N", "NO"), ("CC(=O)C(F)C#N", "NO"),
])
def test_outside_scope_or_competing_sites(inputs):
    assert not list(_products(*inputs))
