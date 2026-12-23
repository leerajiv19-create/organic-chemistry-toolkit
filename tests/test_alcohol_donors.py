"""Independent stock, site and label checks for net O-acyl transfers."""

import pytest
from rdkit import Chem
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from organic_chemistry_toolkit import _alcohol_donors as routes


def _canon(*smiles):
    return tuple(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles)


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


def _cuts(target):
    return {pair for _, _, reverse, *_ in routes._families()
            for pair in _run(reverse, target)}


def test_examples_and_both_carbonate_stock_options():
    assert tuple(row[0] for row in routes._families()) == routes._STEPS
    for _, _, _, _, inputs, expected in routes._families():
        assert set(_products(*inputs)) == {_canon(*expected)}
        assert _canon(*inputs) in _cuts(expected[0])
    cuts = _cuts("CCOC(=O)OC")
    assert cuts == {_canon("CCO", "COC(=O)Cl"), _canon("CO", "CCOC(=O)Cl")}
    for pair in cuts:
        assert set(_products(*pair)) == {_canon("CCOC(=O)OC", "Cl")}
    assert not _cuts("O=C1OCCO1")


@pytest.mark.parametrize("donor,group,acid", [
    ("CC(=O)OC(C)=O", "C(C)=O", "CC(O)=O"),
    ("O=C(Cl)Oc1ccccc1", "C(=O)Oc1ccccc1", "Cl"),
])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_primary_secondary_diol_candidates(donor, group, acid, tag):
    diol = f"C[C{tag}H](O)CO"
    expected = {_canon(f"C[C{tag}H](O{group})CO", acid),
                _canon(diol + group, acid)}
    for substrate in (diol, Chem.MolToSmiles(Chem.MolFromSmiles(diol), rootedAtAtom=4)):
        assert set(_products(substrate, donor)) == expected
    for target, _ in expected:
        assert _canon(diol, donor) in _cuts(target)
    assert set(_products("OCCO", donor)) == {_canon("OCCO" + group, acid)}


def test_inequivalent_anhydride_ends_keep_coproduct_labels():
    assert set(_products("CC[18OH]", "[13CH3]C(=O)[17O]C(C)=O")) == {
        _canon("CC[18O]C(=O)[13CH3]", "CC(=O)[17OH]"),
        _canon("CC[18O]C(=O)C", "[13CH3]C(=O)[17OH]"),
    }


def test_each_acetylation_consumes_a_separate_donor():
    donor = "CC(=O)OC(C)=O"
    monoesters = set(_products("CC(O)CO", donor))
    assert monoesters == {_canon("CC(OC(C)=O)CO", "CC(O)=O"),
                          _canon("CC(O)COC(C)=O", "CC(O)=O")}
    for monoester, acid in monoesters:
        assert not set(_products(monoester, acid))
        assert set(_products(monoester, donor)) == {
            _canon("CC(OC(C)=O)COC(C)=O", acid)}


def test_labelled_chloroformate_preserves_both_partners():
    alcohol = "C[C@H](F)CC(O)C"
    donor = "C[C@@H](CC)[18O][13C](=[17O])[37Cl]"
    target = "C[C@H](F)CC(O[13C](=[17O])[18O][C@H](CC)C)C"
    assert set(_products(alcohol, donor)) == {_canon(target, "[37ClH]")}
    assert _canon(alcohol, donor.replace("[37Cl]", "Cl")) in _cuts(target)


@pytest.mark.parametrize("donor", [
    "CC(=O)Cl", "CCC(=O)OC(C)=O", "CC(=O)O", "COC(=O)OC", "ClC(=O)Cl",
    "NC(=O)Cl", "OCCOC(=O)Cl", "ClC(=O)OCCOC(=O)Cl",
])
def test_wrong_or_multifunctional_stock(donor):
    assert not set(_products("CCO", donor))


@pytest.mark.parametrize("alcohol", [
    "NCCO", "OCCS", "Oc1ccccc1CO", "OCC(=O)O", "OCC(O)CO", "OC(C)(C)C",
    "OCC(O)OC", "OCC[O-]", "CC[O][2H]", "C=CO",
])
def test_out_of_scope_or_competing_nucleophile(alcohol):
    for donor in ("CC(=O)OC(C)=O", "COC(=O)Cl"):
        assert not set(_products(alcohol, donor))
