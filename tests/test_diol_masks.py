"""Independent graph checks for explicit cyclic acetal and ketal donors."""

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions

from organic_chemistry_toolkit import _diol_masks as masks


_RULES = {row[0]: row[1:] for row in masks._families()}


def _keys(*smiles):
    return tuple(Chem.CanonSmiles(s) for s in smiles)


def _run(name, *inputs, reverse=False):
    mols = tuple(Chem.MolFromSmiles(s) for s in inputs)
    if not reverse and any(m.HasSubstructMatch(Chem.MolFromSmarts(q))
                           for q in masks._restrictions()[name].values() for m in mols):
        return set()
    rxn = rdChemReactions.ReactionFromSmarts(_RULES[name][int(reverse)])
    result = set()
    for group in rxn.RunReactants(mols):
        for product in group:
            Chem.SanitizeMol(product)
            Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        result.add(tuple(Chem.MolToSmiles(p) for p in group))
    return result


@pytest.mark.parametrize("name", masks._STEPS)
def test_examples_and_exact_stock_recovery(name):
    assert len(_RULES) == len(masks._STEPS) == len(set(masks._STEPS))
    _, inverse, _, inputs, products = _RULES[name]
    assert _run(name, *inputs) == {_keys(*products)}
    if name in masks._PROTECT:
        assert _run(name, products[0], reverse=True) == {_keys(*inputs)}
    else:
        assert not inverse


@pytest.mark.parametrize("index,diol,ring", [
    (0, "OCCO", "OCCO"),
    (1, "OCCCO", "OCCCO"),
    (0, "[18OH][C@@H](C)[13CH2]O", "[18O][C@@H](C)[13CH2]O"),
    (1, "O[C@H](C)C(F)(F)[C@@H](CC)O", "O[C@H](C)C(F)(F)[C@@H](CC)O"),
])
def test_imide_ketone_and_donor_round_trip(index, diol, ring):
    substrate = "O=C1CCC(=O)N1[C@H](F)C[13C](=O)C"
    target = f"O=C1CCC(=O)N1[C@H](F)C[13C]2(C){ring}2"
    name = masks._KETONE[index]
    assert _run(name, substrate, diol) == {_keys(target, "O")}
    assert _run(name, target, reverse=True) == {_keys(substrate, diol)}
    assert _run(masks._RELEASE[index], target) == {_keys(substrate, diol)}


@pytest.mark.parametrize("index,donor", [(0, "OCCO"), (1, "OCCCO")])
def test_no_second_plain_aldehyde_rule(index, donor):
    assert not _run(masks._ALDEHYDE[index], "CC=O", donor)
    assert not _run(masks._ALDEHYDE[index], "CC1" + donor + "1", reverse=True)


def test_new_center_is_unassigned_and_removed_on_opening():
    donor = "C[C@H](O)CO"
    expected = _keys("CC1O[C@@H](C)CO1", "[18OH2]")
    assert _run(masks._ALDEHYDE[0], "CC=[18O]", donor) == {expected}
    for tag in ("@", "@@"):
        ring = f"C[C{tag}H]1O[C@@H](C)CO1"
        assert _run(masks._RELEASE[0], ring) == {_keys("CC=O", donor)}


def test_spiro_ketal_with_a_branched_donor():
    substrates = ("O=C1CCCCC1", "OC(C)(C)C(C)(C)O")
    product = "C12(CCCCC1)OC(C)(C)C(C)(C)O2"
    assert _run(masks._KETONE[0], *substrates) == {_keys(product, "O")}
    assert _run(masks._KETONE[0], product, reverse=True) == {_keys(*substrates)}
    assert _run(masks._RELEASE[0], product) == {_keys(*substrates)}


@pytest.mark.parametrize("substrate", [
    "CC(=O)CC=O", "CC(=O)CC(=O)C", "O=CCC=O", "COC=O", "CC(=O)N",
    "O=C1CCC(=O)N1", "CC(=O)CO", "CC(=O)C1OCCO1",
])
def test_no_competing_or_wrong_carbonyl(substrate):
    for name in (masks._ALDEHYDE[0], masks._KETONE[0]):
        assert not _run(name, substrate, "CC(O)CO")


@pytest.mark.parametrize("donor", ["OCCCCO", "OCC(O)CO", "COCCO", "OC1CCC1O", "OCC(O)CC=O"])
def test_wrong_donors(donor):
    for name in masks._KETONE:
        assert not _run(name, "CC(=O)C", donor)


def test_unmask_requires_a_single_matched_ring():
    for invalid in ("COC(C)OC", "OC1OCCO1", "CC1OCCCO1", "C1(OCCO1)C2OCCO2"):
        assert not _run(masks._RELEASE[0], invalid)
    assert not _run(masks._RELEASE[1], "CC1OCCO1")
