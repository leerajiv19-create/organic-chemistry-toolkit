import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("hand,tag", [("D", "@"), ("L", "@@")])
def test_protected_amino_acid_partner(hand, tag):
    label = f"THF, DCC, N-acetyl-{hand}-valine"
    report = predict_reaction("CCOC(=O)CN", label)
    expected = Chem.CanonSmiles(f"CC(=O)N[C{tag}H](C(C)C)C(=O)NCC(=O)OCC")
    assert report["favored_groups"] == [(expected,)]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["stereo"] == "pass"
    with pytest.raises(ValueError, match="Conflicting"):
        predict_reaction("NCC(=O)OC", label, solvent="water")


def test_acetal_protection_requires_accessible_oh_pair():
    r = predict_reaction("OCCO", "TsOH, butanal")
    assert r["favored_groups"] == [("CCCC1OCCO1",)]
    assert r["audit"]["independent"][0]["net_balance"] == "pass"
    for start in ("O[C@H]1CCC[C@@H]1O", "OCC(O)CO", "OC1CCCC1O"):
        assert predict_reaction(start, "propanal, TsOH")["candidates"].empty


def test_named_diene_replay_in_template_order():
    alkene = "O=C1C=C[C@@H](C)CC1"
    r = predict_reaction(alkene, "buta-1,3-diene, heat")
    rows = predict_reaction("C=CC=C", "Diels-Alder", second=alkene)["candidates"]
    assert len(rows) == 2
    assert set(rows.products) == set(r["candidates"].products)
    g = generate_mechanism(alkene, "1,3-butadiene, Δ", show=False)
    assert g["steps"].independent_electrons.tolist() == ["pass", "pass"]
    with pytest.raises(ValueError, match="Partner"):
        predict_reaction(alkene, "isoprene", second="C=C")


def test_negative_requires_specific_geometric_block():
    r = predict_reaction("CCC#CC=CC", "maleic anhydride")
    assert r["status"] == "no reaction" and r["candidates"].empty
    assert predict_reaction("C=CC=C", "maleic anhydride")["status"] == "unranked"
    assert predict_reaction("CCC#CC=CC", "maleic anhydride", temperature=130)["status"] == "no prediction"
    assert predict_reaction("CC", "maleic anhydride")["status"] == "no prediction"


def test_aryl_donor_preserves_lithium_and_models_quench_duration():
    group = "c1cccc(C2OCCO2)c1"
    s = f"[Li+].[Cu-]({group}){group}"
    t = "1. ethyl vinyl ketone 2. H3O+"
    r = predict_reaction(s, t)
    assert set(r["candidates"].products) == {("CCC(=O)CCc1cccc(C=O)c1",), ("CCC(=O)CCc1cccc(C2OCCO2)c1",)}
    assert not r["favored_groups"]
    assert all("[Li+]" in changes["coproducts"] for changes in r["candidates"].changes)
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in r["audit"]["independent"])
    steps = generate_mechanism(s, t, show=False)["steps"]
    assert sorted(steps.groupby("path").size()) == [2, 9]
    assert steps.independent_electrons.eq("pass").all()
    assert predict_reaction("c1ccccc1[Cu-]c1ccc(C)cc1", t)["candidates"].empty


def test_nitration_precedes_methoxide():
    r = predict_reaction("Brc1ccccc1", "1. H2SO4, HNO3 2. sodium methoxide")
    assert set(r["candidates"].products) == {(Chem.CanonSmiles(s),) for s in
        ("COc1ccccc1[N+](=O)[O-]", "COc1ccc([N+](=O)[O-])cc1", "Brc1cccc([N+](=O)[O-])c1")}
    assert all(a["mechanism"] == a["net_balance"] == "pass" for a in r["audit"]["independent"])
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction("Brc1ccccc1", "1. NaOMe 2. HNO3/H+")


def test_condition_aliases_preserve_extent_and_stage_order():
    for start, alias, profile in [
        ("COc1ccccc1", "AlCl3, MeC(=O)Cl", "CH3COCl/AlCl3"),
        ("Cc1ccccc1", "NBS, heat", "NBS/hv"),
        ("CC(N(C)C)CC", "1. CH3I 2. Ag2O 3. heat", "excess MeI then Ag2O/H2O then heat"),
        ("C1=CCCCC1", "bromine (one equivalent)", "Br2"),
    ]:
        r = predict_reaction(start, alias)
        assert r["reagent"] == profile and not r["candidates"].empty
    assert len(r["favored_groups"]) == 2
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction("CCN", "1. CH3I 2. Ag2O 3. heat")
