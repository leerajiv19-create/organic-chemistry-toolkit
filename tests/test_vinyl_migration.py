"""Check geometric positions, not a copied E/Z label, on oxygen insertion."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk


_BV = "Baeyer-Villiger oxidation"


@pytest.mark.parametrize("arm", [
    "/C=C/C", r"/C=C\C", "/C=C/C=C/CC", r"/C(Cl)=C\C", "/C(N)=C/C",
    "/[13CH]=C/[C@H](F)CC", r"/C=C\[C@@H](F)CC", "C=CC",
])
def test_vinyl_migration_retains_relative_sides_in_both_directions(arm):
    ketone = Chem.CanonSmiles("CC(=O)" + arm)
    expected = {Chem.CanonSmiles(prefix + arm) for prefix in ("CC(=O)O", "COC(=O)")}
    mol = Chem.MolFromSmiles(ketone)
    reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    for feed in (mol, reversed_mol):
        before = Chem.MolToSmiles(feed)
        for faces in (False, True):
            result = octk.reaction_outcomes(feed, _BV, enumerate_faces=faces)
            assert not result["invalid_outcomes"]
            assert not result["major_outcomes"]
            assert {s for s, in result["outcomes"]} == expected
        assert Chem.MolToSmiles(feed) == before
    for target in expected:
        rows = octk.retrosynthesis(target, return_details=True)
        assert any(r["forward_reaction"] == _BV and r["precursors"] == (ketone,)
                   and r["forward_status"] == "exact_match" for r in rows)


def test_two_distinct_vinyl_groups_keep_independent_geometries():
    result = octk.reaction_outcomes(r"C/C=C/C(=O)/C=C\CC", _BV)
    assert {s for s, in result["outcomes"]} == {
        Chem.CanonSmiles(r"C/C=C/OC(=O)/C=C\CC"),
        Chem.CanonSmiles(r"C/C=C/C(=O)O/C=C\CC"),
    }
