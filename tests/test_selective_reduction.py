"""Matched-site comparisons, chiral catalyst controls and full fragment inventories."""
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


def _checked(start, key, **kwargs):
    report = predict_reaction(start, key, **kwargs)
    assert not report["excluded"] and len(report["candidates"])
    for item in report["audit"]["independent"]:
        assert all(item[x] == "pass" for x in ("mechanism", "atoms", "charge", "skeleton", "net_balance"))
        assert item["status"] != "fail"
    return report


@pytest.mark.parametrize("start,target", [
    ("CC(C)=CCCC(C)(O)C=C", "CC(C)=CCCC(C)(O)CC"),
    ("C=C(C)[C@H]1CC=C(C)C(=O)C1", "CC(C)[C@H]1CC=C(C)C(=O)C1"),
    ("C=CCC(C)=CC", "CCCC(C)=CC"),
    ("[CH2]=CC", "CCC"),
])
def test_wilkinson_accessibility_and_retention(start, target):
    r = _checked(start, "H2/Wilkinson")
    assert r["candidates"].products.tolist() == [(Chem.CanonSmiles(target),)]
    assert not r["surface_paths"]


@pytest.mark.parametrize("start", ["C=CCCC=CC", "C=C(C)CC(C)=C(C)C=C", "C=CC1=CCCCC1"])
def test_do_not_force_selectivity_for_comparable_or_conjugated_sites(start):
    r = _checked(start, "H2/RhCl(PPh3)3")
    assert len(r["candidates"]) >= 2 and not r["favored_groups"]


def test_syn_delivery_does_not_mean_a_surface_catalyst():
    for geometry, count in (("/", 2), ("\\", 1)):
        r = _checked(f"CC/C(C)=C({geometry}CC)C", "H2/Wilkinson")
        assert len(r["candidates"]) == count
        assert not r["favored_groups"] and not r["surface_paths"]


def test_activated_bromide_distinct_from_primary_bromide():
    start = "BrCCC[C@H](C)C(=O)CBr"
    r = _checked(start, "Zn", solvent="AcOH")
    row, = r["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles("BrCCC[C@H](C)C(=O)C"),)
    assert row.changes["coproducts"] == ["[Zn+2]", "[Br-]", "CC(=O)[O-]"]
    r["candidates"].at[0, "products"] = ("CCC[C@H](C)C(=O)CBr",)
    check, = _verify(r, [Chem.MolFromSmiles(start)])
    assert check["atoms"] == "pass" and check["mechanism"] == "fail"


@pytest.mark.parametrize("start", ["CC(=O)c1ccccc1", "O=C1C(Br)=CCCC1", "O=C1CCC2=C1c1ccccc1CC2"])
def test_catalyst_mirror_and_independent_face_review(start):
    s = _checked(start, "(S)-CBS/BH3", solvent="dry THF")
    r = _checked(start, "(R)-CBS/BH3")
    assert len(s["candidates"]) == len(r["candidates"]) == 2
    assert s["candidates"].products.tolist() == r["candidates"].products.tolist()[::-1]
    for report, letter in ((s, "R"), (r, "S")):
        (major,), = report["favored_groups"]
        assert Chem.FindMolChiralCenters(Chem.MolFromSmiles(major))[0][1] == letter
        assert report["audit"]["independent"][0]["stereo"] == "pass"
    s["candidates"].at[0, "products"] = r["favored_groups"][0]
    assert _verify(s, [Chem.MolFromSmiles(start)])[0]["stereo"] == "fail"


@pytest.mark.parametrize("start", ["CCC(C)=O", "CC(=O)C", "CC(=O)c1ccc([C@H](C)CC)cc1"])
def test_ambiguous_branches_or_an_existing_center_withhold_cbs_rank(start):
    r = _checked(start, "(S)-CBS/BH3")
    assert not r["favored_groups"]
    assert not predict_reaction("CC(=O)c1ccccc1", "(S)-CBS/BH3", temperature=65)["favored_groups"]


def test_cbz_alkene_all_extents_and_missing_coproduct():
    start = "C=CCNC(=O)OCc1ccccc1"
    partial = predict_reaction(start, "H2/Pd-C")
    assert set(partial["candidates"].products) == {("CCCN",), ("C=CCN",), ("CCCNC(=O)OCc1ccccc1",)}
    assert not partial["favored_groups"]
    full = _checked(start, "H2/Pd-C (excess)")
    row, = full["candidates"].itertuples()
    assert row.products == ("CCCN",) and row.changes["H2_equivalents"] == 2
    row.changes["coproducts"].remove("O=C=O")
    assert _verify(full, [Chem.MolFromSmiles(start)])[0]["status"] == "fail"


def test_cyclic_amine_and_boc_control():
    r = _checked("O=C(OCc1ccccc1)N1CCCCC1", "H2/Pd-C")
    assert r["candidates"].products.tolist() == [("C1CCNCC1",)]
    assert predict_reaction("CCNC(=O)OC(C)(C)C", "H2/Pd-C")["candidates"].empty


@pytest.mark.parametrize("start,key,solvent", [
    ("CC(=O)CCBr", "Zn/AcOH", ""), ("BrCC(=O)CBr", "Zn/AcOH", ""),
    ("CC(=O)C(Br)CBr", "Zn/AcOH", ""),
    ("BrCC(=O)OC", "Zn/AcOH", ""), ("CC(=O)CBr", "Zn/AcOH", "water"),
    ("CC=O", "(S)-CBS/BH3", ""), ("C=CCCC(C)=O", "(R)-CBS/BH3", ""),
    ("CC(=O)c1ccccc1", "(S)-CBS/BH3", "MeOH"), ("C=CCC=O", "H2/Wilkinson", ""),
    ("C=CC#C", "H2/Wilkinson", ""), ("C=C=C", "H2/Wilkinson", ""),
])
def test_out_of_scope_reductions(start, key, solvent):
    assert predict_reaction(start, key, solvent=solvent)["candidates"].empty
