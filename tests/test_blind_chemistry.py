"""Reaction-family checks using labelled atoms, geometric controls and scope negatives."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction


def _single_products(report):
    return {s for s, in report["candidates"].products}


def test_deuteration_is_syn_and_isotope_sensitive():
    cis = predict_reaction(r"C/C=C\C", "D2/Pd/C", product_formula="C4H8D2")
    trans = predict_reaction("C/C=C/C", "D2/Pd-C")
    assert len(_single_products(cis)) == 1  # meso
    assert len(_single_products(trans)) == 2
    assert _single_products(cis).isdisjoint(_single_products(trans))
    assert all(path["delta"] == {"2H": 2} for path in trans["audit"]["paths"])
    assert predict_reaction("C/C=C/C", "D2/Pd-C", product_formula="C4H10")["candidates"].empty


@pytest.mark.parametrize("substrate", ["CC=CC", "C=CC=C", "CC#C", "C=C.C", "C=CO"])
def test_deuteration_scope(substrate):
    assert predict_reaction(substrate, "D2/Pd-C")["status"] == "no prediction"


def test_aryl_hydration_keeps_carbon_and_both_faces():
    ene = "C/C=C(/c1ccccc1)C"
    expected = {Chem.CanonSmiles(f"CC[C{tag}](O)(C)c1ccccc1") for tag in ("@", "@@")}
    acid = predict_reaction(ene, "H2O/H+", enumerate_faces=True)
    assert {s for s, in acid["favored_groups"]} == expected
    report = predict_reaction(ene, "Hg(OAc)2 then NaBH4", "THF")
    assert _single_products(report) == expected
    assert not report["favored_groups"]
    assert set(report["candidates"].formula) == {("C10H14O",)}
    assert predict_reaction(ene, "Hg(OAc)2 then NaBH4", "MeOH")["candidates"].empty


def test_all_cleavages_in_one_group_including_duplicate_fragments():
    report = predict_reaction("C=CCC=C", "O3/DMS")
    assert report["candidates"].products.tolist() == [("C=O", "C=O", "O=CCC=O")]
    assert report["audit"]["paths"][0]["delta"] == {"O": 4}
    assert predict_reaction("C=C=C", "O3/Me2S")["candidates"].empty
    cyclic = predict_reaction("C1CCC2=C(C1)CCC=C2", "O3/Me2S")
    assert _single_products(cyclic) == {Chem.CanonSmiles("O=CC(=O)CCCCC(=O)CCC=O")}


@pytest.mark.parametrize("halide,expected", [("F", "C=CCC"), ("Cl", "CC=CC")])
def test_conditional_regiochemistry(halide, expected):
    report = predict_reaction(f"CC({halide})CC", "NaOH")
    rows = report["candidates"]
    if halide == "Cl":
        assert report["preferred_elimination"] == [(expected,)]
        assert not report["favored_groups"] and rows["rank"].eq("unranked").all()
        for formula in ("C4H8", "C4H10O"):
            filtered = predict_reaction("CC(Cl)CC", "NaOH", product_formula=formula)
            assert not filtered["favored_groups"]
            assert bool(filtered["preferred_elimination"]) == (formula == "C4H8")
    else:
        assert rows.query("rank == 'favored' and mechanism == 'E2'").products.tolist() == [(expected,)]
        assert predict_reaction("CC(F)CC", "NaOH", "water")["candidates"].empty


def test_conjugation_in_a_flexible_ring():
    result = predict_reaction("BrC1CC=CCC1", "NaOH")
    assert result["favored"] == (Chem.CanonSmiles("C1=CC=CCC1"),)


@pytest.mark.parametrize("reagent,group", [("NaOPr", "OCCC"), ("NaCl", "Cl")])
def test_displacement_inverts_only_the_substituted_carbon(reagent, group):
    substrate = "C[C@H](Br)C[C@@H](C)CC"
    expected = Chem.CanonSmiles(f"C[C@@H]({group})C[C@@H](C)CC")
    for s in (substrate, Chem.CanonSmiles(substrate)):
        result = predict_reaction(s, reagent, "DMF")
        assert result["favored"] == (expected,)


def test_propoxide_competes_only_where_backside_access_permits():
    cis = predict_reaction("C[C@H]1[C@@H](Br)CCCC1", "PrONa", "DMSO")
    assert cis["favored"] is None
    assert not cis["favored_groups"]
    assert cis["preferred_elimination"] == [("CC1=CCCCC1",)]
    assert Chem.CanonSmiles("C[C@H]1[C@H](OCCC)CCCC1") in _single_products(cis)
    crowded = predict_reaction("CC1(C)[C@@H](Br)CCCC1", "NaOPr", "DMF")
    assert _single_products(crowded) == {"CC1(C)C=CCCC1"}


@pytest.mark.parametrize("key,medium,group", [("NaCl", "MeOH", "Cl"), ("MeOH", "", "OC"), ("EtOH", "", "OCC")])
def test_ring_ionization_allows_shift_and_elimination(key, medium, group):
    report = predict_reaction("CC1C(Br)CCCC1", key, medium)
    assert {Chem.CanonSmiles(f"CC1({group})CCCCC1"), "CC1=CCCCC1"} <= _single_products(report)
    assert report["favored"] is None
    assert {row.mechanism for row in report["candidates"].itertuples()} == {"SN1", "E1"}


def test_haloalcohol_closure_depends_on_accessibility_and_medium():
    assert _single_products(predict_reaction("OCCCCBr", "NaNH2")) == {Chem.CanonSmiles("C1CCCO1")}
    assert predict_reaction("OCCCCBr", "NaNH2", "water")["candidates"].empty
    for substrate, product in (("CC(O)C(C)(C)CCCI", "CC1OCCCC1(C)C"), ("CC(I)C(C)(C)CCCO", "C=CC(C)(C)CCCO")):
        report = predict_reaction(substrate, "NaNH2", product_formula="C8H16O")
        assert _single_products(report) == {Chem.CanonSmiles(product)}
