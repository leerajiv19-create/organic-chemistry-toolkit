"""Development checks beyond the scored rows; no exam materials required."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction


@pytest.mark.parametrize("op,partner,expected", [
    ("NaOMe", None, "CC[C@H](O)COC"),
    ("Gilman", "CC[Cu-]CC", "CC[C@H](O)CCC"),
])
def test_epoxide_terminal_attack(op, partner, expected):
    report = predict_reaction("CC[C@H]1CO1", op, second=partner)
    assert report["candidates"].products.tolist() == [(Chem.CanonSmiles(expected),)]
    assert not report["favored_groups"]


@pytest.mark.parametrize("start,op,partner", [
    ("CC1CO1", "Gilman", "C[Cu-]CC"),
    ("OCCC1CO1", "Gilman", "C[Cu-]C"),
    ("CC1OC1C", "NaOMe", None),
    ("C=CC#N", "H2/Raney Ni", None),
    ("CCC=CC", "CHCl3/NaOtBu", None),
    ("CC1(OS(=O)(=O)C)C(C)CCCC1", "KOtBu", None),
])
def test_outside_scope(start, op, partner):
    assert predict_reaction(start, op, second=partner)["candidates"].empty


def test_benzyl_cuprate_acylation_survives_epoxide_scope_filter():
    rows = predict_reaction("O=C(Cl)c1ccccc1", "Gilman", second="[Cu-](Cc1ccccc1)Cc1ccccc1")["candidates"]
    assert (Chem.CanonSmiles("O=C(Cc1ccccc1)c1ccccc1"),) in rows.products.tolist()


def test_acetal_and_ester_are_distinct():
    for start, product in [("CC=O", "CC(OCC)OCC"), ("CC(=O)O", "CC(=O)OCC")]:
        rows = predict_reaction(start, "EtOH/H+")["candidates"]
        assert rows.products.tolist() == [(Chem.CanonSmiles(product),)]
