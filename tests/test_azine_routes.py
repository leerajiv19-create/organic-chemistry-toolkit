"""Independent net endpoints, isotope provenance and exact reverse replay."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from organic_chemistry_toolkit import _azine_routes as routes


def _canonical(*inputs):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in inputs)


def _run(rule, *inputs):
    rx = ReactionFromSmarts(rule)
    assert rx.Validate() == (0, 0)
    for row in rx.RunReactants(tuple(map(Chem.MolFromSmiles, inputs))):
        for mol in row:
            Chem.SanitizeMol(mol)
            assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
        yield tuple(map(Chem.MolToSmiles, row))


def _products(*inputs):
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    blocked = routes._restrictions()
    return {row for name, rule, *_ in routes._families()
            if not any(m.HasSubstructMatch(Chem.MolFromSmarts(pattern))
                       for pattern in blocked[name].values() for m in mols)
            for row in _run(rule, *inputs)}


def _reverse(target):
    return {pair for _, _, rule, *_ in routes._families() for pair in _run(rule, target)}


def test_examples_replay_in_both_directions():
    assert tuple(row[0] for row in routes._families()) == routes._STEPS
    assert set(routes._restrictions()) == set(routes._STEPS)
    for _, forward, reverse, _, inputs, expected in routes._families():
        assert set(_run(forward, *inputs)) == {_canonical(*expected)}
        assert set(_run(reverse, expected[0])) == {_canonical(*inputs)}
        assert _canonical(*expected) in _products(*inputs)


def test_enal_isotopes_and_both_nh_positions():
    enal = "[18O]=[13CH][13C](C)=[12CH][15N]([13CH3])C"
    products = _products(enal, "[14NH2][15NH2]")
    assert products == {
        _canonical("[13cH]1[13c](C)[12cH]" + ns + "1", "[18OH2]", "[13CH3][15NH]C")
        for ns in ("[14nH][15n]", "[15nH][14n]", "[14n][15nH]", "[15n][14nH]")}
    for target, *_ in products:
        inputs = ("O=[13CH][13C](C)=[12CH]N(C)C", "[14NH2][15NH2]")
        assert _canonical(*inputs) in _reverse(target)
        assert (target, "O", "CNC") in _products(*inputs)


def test_asymmetric_enone_and_arylhydrazine_two_regioisomers():
    inputs = ("C[C@H](F)C(=O)C=C(C)N(C)C", "N[15NH]c1ccccc1")
    products = _products(*inputs)
    assert products == {
        _canonical("C[C@H](F)c1cc(C)[15n](-c2ccccc2)n1", "O", "CNC"),
        _canonical("C[C@H](F)c1cc(C)n[15n]1-c1ccccc1", "O", "CNC"),
    }
    for target, *_ in products:
        assert _canonical(*inputs) in _reverse(target)


def test_aryl_enal_and_alkene_geometry_consumed():
    assert _products("O=C/C(c1ccccc1)=C/N(C)C", "NN") == {
        _canonical("c1ccccc1-c1cn[nH]c1", "O", "CNC")}


def test_bromodiazine_thiol_isotopes_and_exact_halide_proposals():
    donor = "C[C@@H](F)C[34SH]"
    target = "C[C@@H](F)C[34S][13c]1ncccn1"
    assert _products("[81Br][13c]1ncccn1", donor) == {_canonical(target, "[81BrH]")}
    proposals = _reverse(target)
    assert proposals == {_canonical(x + "[13c]1ncccn1", donor) for x in ("F", "Cl", "Br")}
    for inputs in proposals:
        assert {row[0] for row in _products(*inputs)} == {_canonical(target)[0]}


def test_competing_sites_and_unactivated_bromide():
    assert _products("Clc1cc(Br)ccn1", "Sc1ccccc1") == {
        _canonical("c1ccccc1Sc1cc(Br)ccn1", "Cl"),
        _canonical("Clc1cc(Sc2ccccc2)ccn1", "Br"),
    }
    assert _products("Brc1ccc(Cl)nc1", "CS") == {_canonical("Brc1ccc(SC)nc1", "Cl")}


@pytest.mark.parametrize("inputs", [
    ("CC(=O)C=C", "NN"), ("CC(=O)C=CN(C)CC", "NN"), ("COC(=O)C=CN(C)C", "NN"),
    ("NC(=O)C=CN(C)C", "NN"), ("O=C1C=C(N(C)C)CCC1", "NN"),
    ("O=CC=CN(C)C", "CNNC"), ("O=CC=CN(C)C", "CC(=O)NN"),
    ("O=CC=CN(C)C", "N[NH3+]"), ("O=CC=CN(C)C", "NO"),
    ("O=CC(C=O)=CN(C)C", "NN"), ("N#CC(=CN(C)C)C=O", "NN"),
    ("Brc1ccccc1", "CS"), ("Brc1cccnc1", "CS"), ("Brc1cc[nH]c1", "CS"),
    ("Brc1ccncc1", "CC(=O)S"), ("Brc1ccncc1", "CSSC"), ("Brc1ccncc1", "C[S-]"),
    ("Clc1ccncc1", "NCCS"), ("Clc1ccncc1", "SCCS"), ("Clc1ccncc1", "SCCBr"),
    ("Fc1ccncc1", "Oc1ccccc1S"), ("Clc1ccnc(C(=O)Cl)c1", "CCS"),
])
def test_competition_and_scope(inputs):
    assert not _products(*inputs)
