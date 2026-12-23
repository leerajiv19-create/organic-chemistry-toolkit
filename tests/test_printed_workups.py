import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("label", ["1. LAH 2. dil. H+", "LiAlH4, ether then dilute H3O+",
                                   "lithium aluminium hydride then mild acid"])
def test_dilute_quench_after_reduction(label):
    result = predict_reaction("CCCC#N", label)
    assert result["candidates"].products.tolist() == [("CCCCN",)]
    assert "basification" in " ".join(result["notes"])


def test_aqueous_acid_and_osmate_workup():
    r = predict_reaction("CCC=NC", "water, H+")
    assert set(r["candidates"].products[0]) == {"CCC=O", "CN"}
    for label in ("1) OsO4 2) H+", "osmium tetroxide then H2O, H+"):
        r = predict_reaction("C=CCC(C)=O", label, enumerate_faces=True)
        assert set(r["candidates"].products) == {(Chem.CanonSmiles(f"OC[C{h}H](O)CC(C)=O"),)
                                                for h in ("@", "@@")}


def test_acid_workup_adds_only_conditional_ketal():
    s = "CC(=O)CCCC=C"
    open_diols = {(f"CC(=O)CCC[C{tag}H](O)CO",) for tag in ("@", "@@")}
    for label in ("OsO4", "OsO4 then water"):
        assert set(predict_reaction(s, label)["candidates"].products) == open_diols
    r = predict_reaction(s, "OsO4 then H+", enumerate_faces=True)
    ketals = {(Chem.CanonSmiles(f"C[C{tag}]12CCC[C{tag}H](O1)CO2"),) for tag in ("@", "@@")}
    assert set(r["candidates"].products) == open_diols | ketals
    assert not r["favored_groups"]
    for i, row in r["candidates"].iterrows():
        if "diol_trap" in row.changes:
            assert r["audit"]["independent"][i]["net_balance"] == "pass"
    g = generate_mechanism(s, "OsO4 then H+", show=False, enumerate_faces=True)
    assert g["steps"].path.nunique() == 2
    assert set(g["steps"].independent_electrons) == {"pass"}


@pytest.mark.parametrize("label,partner,opposite", [
    ("(2E)-pent-2-enal", "CC/C=C/C=O", True),
    ("trans-pent-2-enal", "CC/C=C/C=O", True),
    ("(Z)-pent-2-enal", "CC/C=C\\C=O", False),
    ("cis-pent-2-enal", "CC/C=C\\C=O", False),
])
def test_enal_geometry_propagates_to_both_faces(label, partner, opposite):
    r = predict_reaction("C=CC=C", label, enumerate_faces=True)
    assert r["resolved_partner"] == partner
    assert set(r["candidates"].products) == {
        (Chem.CanonSmiles(f"CC[C{a}H]1CC=CC[C{b}H]1C=O"),)
        for a in ("@", "@@") for b in ("@", "@@") if (a != b) == opposite}
    with pytest.raises(ValueError, match="Conflicting second"):
        predict_reaction("C=CC=C", label, second="CCC=CC=O")


@pytest.mark.parametrize("label", ["H+ then OsO4", "OsO4 then H+, unknown", "dil H+ then LAH",
                                   "pent-3-enal", "(E)-propenal", "H+, H2O, unknown"])
def test_reject_incomplete_or_impossible_instruction(label):
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("C=CC=C", label)


@pytest.mark.parametrize("s,label,product", [
    ("CCC#N", "LAH", "CCCN"), ("CC(=O)NCC", "LiAlH4", "CCNCC"),
    ("CC(C)C(=O)O", "SOCl2", "CC(C)C(=O)Cl"),
])
def test_isolated_group_preference(s, label, product):
    assert predict_reaction(s, label)["favored_groups"] == [(Chem.CanonSmiles(product),)]
    assert not predict_reaction(s, label, solvent="water")["favored_groups"]


def test_ionic_and_acid_endpoints_are_separate():
    s = "CC[Mg]Br"
    assert predict_reaction(s, "dry ice")["candidates"].products.tolist() == [("CCC(=O)[O-]",)]
    assert predict_reaction(s, "1. CO2 2. H3O+")["candidates"].products.tolist() == [("CCC(=O)O",)]


def test_hydrolysis_extent_does_not_erase_early_endpoint():
    s = "CCNC(=O)CC/C=N/C"
    report = predict_reaction(s, "H+, water")
    assert {tuple(sorted(row)) for row in report["candidates"].products} == {
        ("CCNC(=O)CCC=O", "CN"), ("CCN", "CN", "O=CCCC(=O)O")}
    assert not report["favored_groups"]
    steps = generate_mechanism(s, "H+, water", show=False)["steps"]
    assert sorted(steps.groupby("path").size()) == [6, 12]
    assert set(steps.independent_electrons) == {"pass"}
    assert len(predict_reaction(s, "H+, water", temperature=20)["candidates"]) == 1


@pytest.mark.parametrize("s,t,expected", [
    ("CNCCC(C)=O", "H+, formaldehyde", "CN1CCC(=O)CC1"),
    ("CC1(OCCO1)CCCCNC", "1) H3O+ 2) H+, sodium cyanoborohydride", "CN1CCCCC1C"),
])
def test_iminium_stage_order(s, t, expected):
    result = predict_reaction(s, t)
    assert result["candidates"].products.tolist() == [(Chem.CanonSmiles(expected),)]
    audit, = result["audit"]["independent"]
    assert audit["mechanism"] == audit["net_balance"] == "pass"
