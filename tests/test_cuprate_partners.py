"""Exact partner identity and formal atom/charge inventories for dry Cu transfers."""

from collections import Counter
from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _carbon_transfer as transfer
from organic_chemistry_toolkit import _reagent_interpreter as reagents


def _inventory(*structures):
    graph = Chem.AddHs(Chem.MolFromSmiles(".".join(structures)))
    return Counter((a.GetAtomicNum(), a.GetIsotope()) for a in graph.GetAtoms()), Chem.GetFormalCharge(graph)


@pytest.mark.parametrize("label, drawing, anion", [
    ("phenethyllithium", "[Li]CCc1ccccc1", "c1ccccc1CC[Cu-]CCc1ccccc1"),
    ("benzyllithium", "c1ccccc1C[Li]", "c1ccccc1C[Cu-]Cc1ccccc1"),
    ("n-butyllithium", "[Li]CCCC", "CCCC[Cu-]CCCC"),
])
def test_two_copies_and_separate_lithium_iodide(label, drawing, anion):
    key, second, *_ = reagents._interpret(f"2 equiv. {label}, CuI", None, "", drawing)
    assert key == transfer._PREPARE and second is None
    m = Chem.MolFromSmiles(drawing)
    raw, = transfer._prepare(m, "dryether", None, [])
    row = SimpleNamespace(**raw)
    assert row.products == (Chem.CanonSmiles("[Li+]." + anion),)
    assert _inventory(drawing, drawing, "[Cu+].[I-]") == _inventory(*row.products, *row.changes["coproducts"])
    endpoint, *_ = transfer._prepared_endpoint(m, row)
    assert Chem.MolToSmiles(endpoint) == row.products[0]
    row.changes["coproducts"] = ("[I-]",)
    assert transfer._prepared_endpoint(m, row)[0] is None


@pytest.mark.parametrize("drawing", [
    "c1ccccc1[Li]", "CC([Li])c1ccccc1", "CC([Li])C", "[Li]CCc1ccccc1.O",
    "[Li]CCc1ccc(O)cc1", "[Li]CC=C", "[Li]Cc1ccccc1-c1ccccc1", "[Li][13CH2]c1ccccc1",
])
def test_excluded_lithium_structures(drawing):
    assert not transfer._prepare(Chem.MolFromSmiles(drawing), "", None, [])


@pytest.mark.parametrize("phrase", [
    "2 benzyllithium", "2 phenyllithium", "1 phenethyllithium", "2 phenethyllithium extra",
    "2 phenethylmagnesium bromide", "2 4-methylbenzyllithium",
])
def test_wrong_identity_or_amount(phrase):
    assert not transfer._preparation(Chem.MolFromSmiles("[Li]CCc1ccccc1"), (phrase, "cui"))


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_remote_configuration_on_both_copies(tag):
    m = Chem.MolFromSmiles(f"[Li]C[C{tag}H](C)c1ccccc1")
    raw, = transfer._prepare(m, "ether", None, [])
    arm = f"C[C{tag}H](C)c1ccccc1"
    expected = Chem.CanonSmiles(f"[Li+].[Cu-]({arm}){arm}")
    assert raw["products"] == (expected,)
    endpoint, *_ = transfer._prepared_endpoint(m, SimpleNamespace(**raw))
    assert Chem.MolToSmiles(endpoint) == expected


@pytest.mark.parametrize("medium, temperature", [("water", None), ("meoh", None), ("thf", 80)])
def test_medium_and_temperature(medium, temperature):
    assert not transfer._prepare(Chem.MolFromSmiles("[Li]Cc1ccccc1"), medium, temperature, [])
    assert not transfer._predict(Chem.MolFromSmiles("BrC=C(C)C"), Chem.MolFromSmiles("C[Cu-]C"),
                                 medium, temperature, [])


@pytest.mark.parametrize("label, drawing, expected", [
    ("1-bromo-2-methylprop-1-ene", "CC(C)=CBr", "CCC=C(C)C"),
    ("1-iodo-2-methylprop-1-ene", "IC=C(C)C", "CC(C)=CCC"),
    ("2-bromoprop-1-ene", "C=C(Br)C", "C=C(C)CC"),
    ("iodoethene", "C=CI", "CCC=C"),
    ("1-bromocyclohex-1-ene", "C1CCC=C(Br)C1", "CCC1=CCCCC1"),
])
def test_named_electrophile_and_drawn_orientation(label, drawing, expected):
    salt = "[Li+].CC[Cu-]CC"
    key, named, _ = reagents._named_first(label, salt)
    assert key == transfer._KEY and Chem.CanonSmiles(named) == Chem.CanonSmiles(drawing)
    for structure in (named, drawing):
        m, p = map(Chem.MolFromSmiles, (structure, salt))
        raw, = transfer._predict(m, p, "ether", None, [])
        row = SimpleNamespace(**raw)
        assert row.products == (Chem.CanonSmiles(expected),)
        assert not row.changes["net_inputs"]
        assert _inventory(structure, salt) == _inventory(*row.products, *row.changes["coproducts"])
        endpoint, *_ = transfer._endpoint(m, p, row)
        assert Chem.MolToSmiles(endpoint) == row.products[0]
        assert len(transfer._path(m, p, row)) == 1
        row.sites[1] = row.sites[2]
        assert transfer._endpoint(m, p, row)[0] is None


@pytest.mark.parametrize("drawing", [
    "BrC=CC", "Br/C=C/C", "Br/C=C\\C", "IC=C(C)CC", "BrC=CC=C", "BrCC=C",
    "ClC=C", "BrC=CBr", "BrC=C1CCCCC1", "BrC=C(C)C.O", "Brc1ccccc1",
])
def test_no_geometry_guess_or_ambiguous_site(drawing):
    assert not transfer._predict(Chem.MolFromSmiles(drawing), Chem.MolFromSmiles("C[Cu-]C"), "", None, [])


@pytest.mark.parametrize("name", [
    "1-bromo-2-methylprop-1-ene extra", "3-bromo-2-methylprop-1-ene",
    "1-bromoprop-1-ene", "(e)-1-bromoprop-1-ene", "1-chloro-2-methylprop-1-ene",
])
def test_no_partial_electrophile_name(name):
    assert transfer._electrophile(name) is None


@pytest.mark.parametrize("partner", [
    "C[Cu-]CC", "CCCC[Cu-]CC(C)C", "CC(C)[Cu-]C(C)C", "c1ccccc1[Cu-]c1ccccc1",
    "C[Cu-]C.[Li+].O", "C[Cu-]C.[Na+]", "CC[Li]", "CC[Mg]Br",
])
def test_only_equivalent_primary_or_methyl_arms(partner):
    assert not transfer._predict(Chem.MolFromSmiles("BrC=C(C)C"), Chem.MolFromSmiles(partner), "", None, [])
