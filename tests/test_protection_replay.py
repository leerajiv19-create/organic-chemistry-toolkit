"""Candidate-specific carbonyl protection and aqueous deprotection."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism
from organic_chemistry_toolkit.electron_flow import _inventory, _transfer


def _replay(steps, expected):
    assert steps.step.tolist() == list(range(1, 8))
    assert steps.verified.all() and steps.electrons_per_arrow.eq(2).all()
    params = Chem.SmilesParserParams()
    params.removeHs = False
    initial = Chem.MolFromSmiles(steps.iloc[0].mapped_before, params)
    state = Chem.RenumberAtoms(initial, sorted(
        range(initial.GetNumAtoms()), key=lambda i: initial.GetAtomWithIdx(i).GetAtomMapNum()))
    inventory = _inventory(state)
    for row in steps.itertuples():
        assert Chem.MolToSmiles(state) == row.mapped_before
        state = _transfer(state, [(s, t, 0) for s, t in row.transfers])
        assert _inventory(state) == inventory
    for atom in state.GetAtoms():
        atom.SetAtomMapNum(0)
    assert Chem.MolToSmiles(state) == steps.iloc[-1].after
    assert sorted(Chem.MolToSmiles(Chem.RemoveHs(state)).split(".")) == sorted(expected)
    return state


def test_protection_uses_candidate_site_and_retains_other_carbonyl():
    report = generate_mechanism("CC(=O)CCC=O", "ethylene glycol/H+", show=False)
    assert report["status"] == "unranked"
    expected = {"CC(=O)CCC1OCCO1": (5, 6, 1, 2), "CC1(CCC=O)OCCO1": (1, 2, 5, 6)}
    assert {p for p, in report["candidates"].products} == set(expected)
    for path, (product,) in enumerate(report["candidates"].products, 1):
        c, o, other_c, other_o = expected[product]
        steps = report["steps"]
        final = _replay(steps[steps.path == path], [product, "O", "[OH3+]"])
        assert all(final.GetBondBetweenAtoms(c, i) for i in (7, 10))
        assert final.GetAtomWithIdx(o).GetTotalNumHs(includeNeighbors=True) == 2
        assert final.GetBondBetweenAtoms(other_c, other_o).GetBondTypeAsDouble() == 2
        selected = generate_mechanism("CC(=O)CCC=O", "ethylene glycol/H+", path_number=path, show=False)
        assert selected["steps"].equals(steps[steps.path == path].reset_index(drop=True))


@pytest.mark.parametrize("substrate, product", [
    ("CC(O)CCC1OCCO1", "CC(O)CCC=O"),
    ("C[C@H](O)CCC1OCCO1", "C[C@H](O)CCC=O"),
])
def test_deprotection_water_supplies_carbonyl_oxygen(substrate, product):
    report = generate_mechanism(substrate, "H2O/H+", show=False)
    assert report["candidates"].products.tolist() == [(product,)]
    final = _replay(report["steps"], [product, "OCCO", "[OH3+]"])
    assert final.GetBondBetweenAtoms(5, 10).GetBondTypeAsDouble() == 2
    assert all(final.GetBondBetweenAtoms(i, i + 1) for i in (6, 7, 8))


def test_bruice_p772_pentan_3_one_glycol_equilibrium():
    ketone, ketal = "CCC(=O)CC", "CCC1(CC)OCCO1"
    forward = generate_mechanism(ketone, "ethylene glycol/H+", show=False)
    reverse = generate_mechanism(ketal, "H2O/H+", show=False)
    _replay(forward["steps"], [ketal, "O", "[OH3+]"])
    _replay(reverse["steps"], [ketone, "OCCO", "[OH3+]"])


def test_substituted_diol_cannot_be_reported_as_ethylene_glycol():
    report = generate_mechanism("CC1OC(C)CO1", "H2O/H+", show=False)
    assert report["steps"].empty
    assert any("ethylene glycol acetal" in note for note in report["notes"])
