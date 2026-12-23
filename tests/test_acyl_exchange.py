"""Compare the isolated acyl fragment and the complete ionic endpoint."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("start,key,product,extras", [
    ("CCC(=O)Cl", "H3O+", "CCC(=O)O", "[OH3+].[Cl-]"),
    ("CCC(=O)Cl", "NaOAc", "CCC(=O)OC(C)=O", "[Cl-]"),
    ("CCC(=O)OC", "H3O+", "CCC(=O)O", "CO.[OH3+]"),
    ("CCC(=O)OC", "aniline", "CCC(=O)Nc1ccccc1", "CO"),
    ("CCC(=O)N", "H3O+", "CCC(=O)O", "[NH4+].O"),
    ("CC(=O)N(C)C", "H3O+", "CC(=O)O", "C[NH2+]C.O"),
    ("CC(=O)[18O]CC", "H3O+", "CC(=O)O", "CC[18OH].[OH3+]"),
    ("COC(=O)C[C@H](C)CC", "H3O+", "OC(=O)C[C@H](C)CC", "CO.[OH3+]"),
    ("CCOC(=O)c1ccccc1", "MeNH2", "CNC(=O)c1ccccc1", "CCO"),
])
def test_acyl_ledger(start, key, product, extras):
    report = predict_reaction(start, key)
    assert report["candidates"].products.tolist() == [(Chem.CanonSmiles(product),)]
    assert not report["favored_groups"]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["mechanism"] == check["skeleton"] == "pass"
    steps = generate_mechanism(start, key, show=False)["steps"]
    assert set(steps.independent_electrons) == {"pass"}
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(product + "." + extras)


@pytest.mark.parametrize("start,key,options", [
    ("CCC(=O)OC", "NaOAc", {}), ("CCC(=O)N", "NaOAc", {}), ("CCC(=O)N", "aniline", {}),
    ("CC(=O)N", "H3O+", {"temperature": 10}), ("CC(=O)OC", "H3O+", {"solvent": "dry THF"}),
    ("CC(=O)Cl", "NaOAc", {"solvent": "water"}), ("CC(=O)OC", "aniline", {"temperature": 20}),
    ("COC(=O)OC", "H3O+", {}), ("CC(=O)OC(C)(C)C", "H3O+", {}),
])
def test_no_unjustified_exchange(start, key, options):
    assert predict_reaction(start, key, **options)["candidates"].empty


@pytest.mark.parametrize("partner", ["CN", "CNC", "Nc1ccccc1", "CCO", "CCS", "Sc1ccccc1"])
def test_acid_scavenging_matches_discovered_endpoint(partner):
    args = "CCC(=O)Cl", "acyl chloride + nucleophile"
    prediction = predict_reaction(*args, second=partner)
    expected = prediction["discovered_paths"][1]["smiles"]
    steps = generate_mechanism(*args, second=partner, show=False)["steps"]
    assert set(steps.independent_electrons) == {"pass"}
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(expected)
