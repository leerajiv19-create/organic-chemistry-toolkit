"""Original page layouts and textbook-derived chemistry controls, no private files."""

import pytest
from PIL import Image, ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit import _reaction_rows as reader


def test_page_rows_skip_completed_scheme_and_preserve_conditions():
    image = Image.new("RGB", (810, 580), "white")
    pen = ImageDraw.Draw(image)
    for y in (110, 270, 430):
        pen.line([(100, y), (142, y-25), (184, y)], "black", 3)
        pen.line((255, y, 510, y), "black", 3)
        pen.polygon([(510, y), (488, y-7), (488, y+7)], "black")
        pen.text((320, y-23), "Br2", fill="black")
    pen.text((301, 281), "MeOH", fill="black")
    pen.line([(570, 430), (612, 405), (654, 430)], "black", 3)
    rows = list(reader._rows(image))
    assert len(rows) == 2
    assert rows[0][2] and rows[0][3] is None
    assert rows[1][2] and rows[1][3]


def test_condition_conflicts_and_glycol_require_evidence(monkeypatch):
    image = Image.new("L", (120, 35))
    monkeypatch.setattr(reader.labels, "_read", lambda *a, **kw: (["HBr", "HCl"], []))
    assert reader._conditions(image, None)[1] is None
    acid = image.copy()
    monkeypatch.setattr(reader.labels, "_read",
                        lambda im, **kw: (["TsOH (cat)" if im is acid else "HOOH"], []))
    monkeypatch.setattr(reader.reader, "_review_readings", lambda *a: ["OCCO", "OO"])
    assert reader._conditions(image, acid)[1] is None


def test_workup_is_not_solvent():
    assert reader._condition("a)LiAlH4,ether", "b)H3O+wkup") == ("LiAlH4", "ether", "")
    assert reader._condition("BH3", "") is None
    assert reader._condition("a)BH3·THF", "b)H2O2,NaOH") == ("BH3", "THF", "")
    assert reader._condition("Br2,FeBr3", "") == ("Br2/FeBr3", "", "")
    assert reader._condition("Br2,unknown", "") is None
    assert reader._condition("HCl,H2O(excess)", "") == ("HCl", "water", "")


def test_ordered_conditions_require_complete_evidence(monkeypatch):
    images = [Image.new("RGB", (50, 32)) for _ in range(8)]
    top, bottom, bromide, magnesium, addition, workup, label, partner = images
    parts = {id(top): [bromide, magnesium], id(bottom): [addition, workup],
             id(addition): [label, partner]}
    text = {id(bromide): ["1)PBr3"], id(magnesium): ["2)a)Mg,ether"],
            id(addition): ["b)"], id(workup): ["c)mildH3O+workup"]}
    monkeypatch.setattr(reader, "_parts", lambda image, horizontal: parts[id(image)])
    monkeypatch.setattr(reader, "_texts", lambda image: text[id(image)])
    readings = ["CC=O", "CC=O"]
    monkeypatch.setattr(reader.reader, "_review_readings", lambda *a: readings)
    assert reader._ordered(top, bottom)[1] == ("PBr3 then Mg then carbonyl", "ether", "CC=O")
    readings[1] = "CCC=O"
    assert reader._ordered(top, bottom) is None
    readings[1] = "CC=O"
    text[id(magnesium)].append("2)a)Mg,water")
    assert reader._ordered(top, bottom) is None
    parts[id(top)].reverse()
    assert reader._ordered(top, bottom) is None


def test_ordered_grignard_conserves_carbon_and_records_each_face():
    report = predict_reaction("CCCCO", "PBr3 then Mg then carbonyl", second="O=Cc1ccccc1", solvent="ether")
    assert not report["favored_groups"]
    assert set(report["candidates"].products) == {
        ("CCCC[C@H](O)c1ccccc1",), ("CCCC[C@@H](O)c1ccccc1",)}
    for row in report["candidates"].itertuples():
        steps = row.changes["steps"]
        assert [s["template"] for s in steps] == [
            "PBr3 alcohol substitution", "Grignard formation", "Grignard addition"]
        assert steps[0]["product"] == "CCCCBr"
        assert steps[1]["product"] == steps[2]["inputs"][1]
        assert steps[2]["product"] == row.products[0]


def test_acetal_sequence_and_diester():
    report = predict_reaction("COC(OC)CCc1ccccc1N", "H3O+ then TsOH")
    assert report["candidates"].products.tolist() == [("C1=Nc2ccccc2CC1",)]
    assert report["candidates"].changes.iloc[0]["steps"][0]["product"] == "Nc1ccccc1CCC=O"
    report = predict_reaction("CCCC(=O)OCCOC(=O)CCC", "NaOH", solvent="water")
    assert report["candidates"].products.tolist() == [
        ("CCCC(=O)[O-]", "CCCC(=O)[O-]", "OCCO", "[Na+]", "[Na+]")]
    assert "sufficient NaOH" in report["notes"][0]


@pytest.mark.parametrize("substrate,profile,partner,medium", [
    ("CCCO", "PBr3 then Mg then carbonyl", "CC=O", "water"),
    ("CCCO", "PBr3 then Mg then carbonyl", "C#CC=O", "ether"),
    ("CCCO", "PBr3 then Mg then carbonyl", "OCC=O", "THF"),
    ("CC(O)C", "PBr3 then Mg then carbonyl", "CC=O", "ether"),
    ("COC(OC)CCc1ccc(N)cc1", "H3O+ then TsOH", None, ""),
    ("O=C(O)CCCCC(=O)O", "P2O5", None, ""),
    ("O=C(O)c1ccccc1O", "CH3I/K2CO3", None, ""),
    ("CC(=O)OC", "NaOH/H2O (excess)", None, "MeOH"),
    ("Fc1cccc([N+](=O)[O-])c1", "alkylamine/SNAr", "CCN", ""),
    ("CC(C)=C", "H2SO4/benzene", "Cc1ccccc1", ""),
    ("C=CC#CC", "Hg(OAc)2/H2O", None, ""),
    ("C1=CCC=CC1", "HCl (cold)", None, ""),
])
def test_profile_abstentions(substrate, profile, partner, medium):
    assert predict_reaction(substrate, profile, second=partner, solvent=medium)["candidates"].empty


def test_diene_capture_does_not_claim_a_unique_product():
    for reagent in ("HCl (cold)", "HCl/FeCl3"):
        report = predict_reaction("CC1=CCCC=C1", reagent)
        assert not report["favored_groups"]
        assert {("C[C@]1(Cl)C=CCCC1",), ("C[C@@]1(Cl)C=CCCC1",),
                ("CC1=C[C@H](Cl)CCC1",), ("CC1=C[C@@H](Cl)CCC1",)} <= set(report["candidates"].products)


@pytest.mark.parametrize("substrate,partner,expected", [
    ("CCCC=O", "NC1CCCCC1", "CCC/C=N/C1CCCCC1"),  # 25.8
    ("CCC(C)=O", "Nc1ccccc1C(=O)c1ccccc1", r"CC/C(C)=N\c1ccccc1C(=O)c1ccccc1"),  # 30.5
])
def test_imine_geometry_candidates(substrate, partner, expected):
    report = predict_reaction(substrate, "primary amine/H+", second=partner)
    assert not report["favored_groups"]
    products = report["candidates"].products.tolist()
    assert len(products) == 2 and (Chem.CanonSmiles(expected),) in products


def test_amine_scope():
    result = predict_reaction("CC(C)C=O", "secondary amine/H+", second="N1CCCC1")  # 26.11
    assert result["candidates"].products.tolist() == [("CC(C)=CN1CCCC1",)]
    assert predict_reaction("CC=O", "primary amine/H+", second="CC(=O)N")["candidates"].empty


def test_new_site_only():
    report = predict_reaction("C=C(C)CC(O)C", "BH3")
    assert len(report["candidates"]) == 2
    for s, in report["candidates"].products:
        centers = Chem.FindMolChiralCenters(Chem.MolFromSmiles(s), includeUnassigned=True)
        assert len(centers) == 2 and sum(c == "?" for _, c in centers) == 1
    # 19.8: check connectivity separately from the two predicted faces.
    products = predict_reaction("C=C(C)c1ccc2ccccc2c1", "BH3")["candidates"].products
    assert len(products) == 2
    assert {Chem.CanonSmiles(s, useChiral=False) for s, in products} == {
        Chem.CanonSmiles("OCC(C)c1ccc2ccccc2c1")}


def test_hemiacetal_formation_retains_existing_stereo():
    result = predict_reaction("C[C@@H](O)CCCC=O", "TsOH (cat)")
    assert set(result["candidates"].products) == {
        ("C[C@@H]1CCC[C@@H](O)O1",), ("C[C@@H]1CCC[C@H](O)O1",)}
    assert not result["favored_groups"]


def test_polar_hydride_shift_scope():
    assert predict_reaction("C=CC(C)C", "HBr", solvent="CHCl3")["favored"] == ("CCC(C)(C)Br",)
    assert predict_reaction("C=CC(C)CC", "HBr", solvent="CH2Cl2")["favored"] == ("CCC(C)(Br)CC",)
    for medium in ("", "water", "MeOH"):
        assert not predict_reaction("C=CC(C)C", "HBr", solvent=medium)["favored_groups"]
    assert predict_reaction("C=CC(C)C", "HBr/ROOR", solvent="CHCl3")["favored"] != ("CCC(C)(C)Br",)
