import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("start,alkyne,alkene,formula", [
    ("BrCCC", "C#CCCC", "C=CC", "C3H6"), ("CCCCCI", "C#CCCCCC", "C=CCCC", "C5H10"),
])
def test_default_acetylide_assumes_dry_unheated_conditions(start, alkyne, alkene, formula):
    report = predict_reaction(start, "NaCCH")
    assert report["favored"] == (alkyne,)
    assert report["minor_groups"] == [(alkene,)]
    assert any("assume a dry" in text for text in report["notes"])
    assert not predict_reaction(start, "NaCCH", temperature=70)["favored_groups"]
    assert not predict_reaction("CC(C)CBr", "NaCCH")["favored_groups"]
    filtered = predict_reaction(start, "NaCCH", product_formula=formula)
    assert filtered["candidates"].products.tolist() == [(alkene,)]
    assert not filtered["favored_groups"] and not filtered["minor_groups"]


def test_alkylation_competition_and_history_isolation():
    dry = predict_reaction("CCCCBr", "NaCCH", "dry THF")
    assert dry["favored_groups"] == [("C#CCCCC",)]
    assert {p["moves"] for p in dry["discovered_paths"].values()} == {"E2", "substitution"}
    dry["discovered_paths"][1]["steps"].clear()
    hot = predict_reaction("CCCCBr", "[Na+].[C-]#C", "dry THF", temperature=70)
    assert not hot["favored_groups"] and hot["discovered_paths"][1]["steps"]
    assert predict_reaction("CCCCBr", "NaCCH", "water")["candidates"].empty
    assert predict_reaction("CC(C)(C)CBr", "NaCCH")["candidates"].empty


@pytest.mark.parametrize("partner,product", [("CN", "CNC(=O)c1ccccc1"), ("CCO", "CCOC(=O)c1ccccc1")])
def test_only_neutral_acyl_endpoint(partner, product):
    r = predict_reaction("O=C(Cl)c1ccccc1", "acyl chloride + nucleophile", second=partner)
    assert r["candidates"].products.tolist() == [(product,)]
    assert len(r["discovered_paths"][1]["steps"]) == 3
    assert predict_reaction("CC(=O)Cl", "aniline", "water")["candidates"].empty


def test_sulfonate_exchange_and_competing_capture():
    r = predict_reaction("CCCCOS(=O)(=O)C", "KI", "acetone")
    assert r["candidates"].products.tolist() == [("CCCCI",)]
    assert "CS(=O)(=O)[O-]" in r["discovered_paths"][1]["smiles"]
    solvolysis = predict_reaction("CC(C)(C)OS(=O)(=O)C", "MeOH")
    assert set(solvolysis["candidates"].mechanism) == {"SN1", "E1"}
    assert not solvolysis["favored_groups"]


def test_activated_aryl_bromide_replay_and_meta_control():
    steps = generate_mechanism("Brc1ccc([N+](=O)[O-])cc1", "alkylamine/SNAr",
                               second="CN", show=False)["steps"]
    assert steps.verified.all()
    assert Chem.CanonSmiles(steps.after.iloc[-1]) == Chem.CanonSmiles("CNc1ccc([N+](=O)[O-])cc1.C[NH3+].[Br-]")
    assert predict_reaction("Brc1cccc([N+](=O)[O-])c1", "alkylamine/SNAr", second="CN")["candidates"].empty


def test_site_specific_geometry_and_symmetry():
    result = predict_reaction("CCC(C)=O", "NaBH4", enumerate_faces=True)
    for i, face in enumerate(result["candidates"].hydride_face, 1):
        assert face in result["audit"]["geometry"][i]["note"]
    assert not result["favored_groups"]
    chair = predict_reaction("C[C@H]1CCCC[C@@H]1Br", "KOtBu")
    assert chair["audit"]["geometry"][1]["conformers"] > 0
    for tag in ("@", "@@"):
        r = predict_reaction(f"C[C@H]1CC[C{tag}H](Br)CC1", "NaSMe")
        assert r["audit"]["independent"][0]["stereo"] == "pass"
