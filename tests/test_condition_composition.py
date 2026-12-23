import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction


@pytest.mark.parametrize("label", [
    "Ozonolysis and reductive workup", "reductive ozonolysis", "O₃ followed by reductive work-up",
    "1. ozone 2. reductive workup", "ozonolysis with reductive workup",
])
def test_ozone_workup_and_multiplicity(label):
    assert predict_reaction("CC=CC=CC", label)["candidates"].products.tolist() == [
        ("CC=O", "CC=O", "O=CC=O")]


def test_workup_direction():
    assert predict_reaction("CC=CC", "oxidative ozonolysis")["candidates"].products.tolist() == [
        ("CC(=O)O", "CC(=O)O")]
    for label in ("reductive workup then ozone", "ozonolysis", "ozonolysis and reductive workup, H2O2"):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction("CC=CC", label)


@pytest.mark.parametrize("ring", ["C1CCCC1", "C1CCCCC1"])
def test_ring_is_spectator_in_claisen(ring):
    start = "COC(=O)CC" + ring
    result = predict_reaction(start, "NaOMe, MeOH")
    row, = result["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles(f"COC(=O)C(C{ring})C(=O)CC{ring}"),)
    assert row.changes["workup_assumed"] and not result["favored_groups"]
    assert result["audit"]["independent"][0]["mechanism"] == "pass"
    assert predict_reaction("COC(=O)" + ring, "NaOMe, MeOH")["candidates"].empty
    assert predict_reaction("O=C1CCCO1", "NaOMe, MeOH")["candidates"].empty


@pytest.mark.parametrize("start,product", [
    ("CCCO", "CCCCN"), ("C[C@H](O)CCC", "C[C@@H](CN)CCC"),
    ("C[C@@H](O)CCC", "C[C@H](CN)CCC"), ("OCC[C@H](C)CC", "NCCC[C@H](C)CC"),
])
def test_activation_then_homologation(start, product):
    for label in ("1. TsCl, Et3N 2. NaCN 3. LiAlH4 4. H3O+",
                  "triethylamine, MsCl then KCN then LAH then water"):
        result = predict_reaction(start, label)
        row, = result["candidates"].itertuples()
        assert row.products == (Chem.CanonSmiles(product),) == result["favored"]
        assert len(row.changes["steps"]) == 3
        nitrile = Chem.MolFromSmiles(row.changes["steps"][1]["product"])
        assert nitrile.HasSubstructMatch(Chem.MolFromSmarts("C#N"))
        check, = result["audit"]["independent"]
        assert check["net_balance"] == check["mechanism"] == "pass"


def test_no_implicit_reduction_or_wrong_order():
    label = "TsCl, Et3N then NaCN"
    assert predict_reaction("CCO", label)["favored"] == ("CCC#N",)
    for start in ("OCCO", "OC1CCCCC1", "CC(C)(C)O", "CC(C)(C)CO", "CC(=O)CCO"):
        assert predict_reaction(start, label)["candidates"].empty
    for bad in (label + " then LAH", label + " then water then LAH", "TsCl, Et3N, NaCN"):
        with pytest.raises(ValueError, match="Unsupported"):
            predict_reaction("CCO", bad)


@pytest.mark.parametrize("tail", ["CCCCCO", "C[C@H](C)CC", "c1ccccc1"])
def test_active_ester_preserves_tail_and_charge(tail):
    result = predict_reaction("O=C(O)" + tail, "Et3N, 2-chloro-N-methylpyridinium")
    row, = result["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles("C[n+]1ccccc1OC(=O)" + tail),)
    assert not result["favored_groups"]
    check, = result["audit"]["independent"]
    assert check["mechanism"] == check["net_balance"] == check["charge"] == "pass"


def test_activation_requires_one_acid_and_correct_partner():
    for start in ("O=C(O)CCC(=O)O", "CC(=O)OC", "NCC(=O)O"):
        assert predict_reaction(start, "2-chloro-1-methylpyridinium, Et3N")["candidates"].empty
    for wrong in ("C[n+]1cccc(Cl)c1", "Clc1ccccn1"):
        assert predict_reaction("CC(=O)O", "2-chloropyridinium activation with Et3N", second=wrong)[
            "candidates"].empty
