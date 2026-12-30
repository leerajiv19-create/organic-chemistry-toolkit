"""Redox endpoint controls leave predictor verdicts and formula columns stale."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("geometry", ["/", "\\"])
def test_luche_transfer_keeps_alkene_and_remote_stereo(geometry):
    import organic_chemistry_toolkit as octk
    start = f"C/C=C{geometry}[13C](=[18O])C[C@H](OC)C"
    target = Chem.CanonSmiles(f"C/C=C{geometry}[13CH]([18OH])C[C@H](OC)C")
    report = octk.generate_mechanism(start,"Luche",show=False)
    assert report["candidates"].products.tolist() == [(target,)]
    attack, proton = report["steps"].itertuples()
    assert attack.mapped_after == proton.mapped_before
    assert attack.independent_electrons == proton.independent_electrons == "pass"
    assert attack.transfers[1] == ((3,4),4) and proton.transfers[0][0] == 4
    assert sorted(Chem.MolToSmiles(Chem.MolFromSmiles(proton.after)).split(".")) == sorted(
        [target,"B","[OH-]"])
    assert any("Cerium coordination" in note for note in report["notes"])


def test_luche_paths_cannot_exchange_sites_or_products():
    import organic_chemistry_toolkit as octk
    from organic_chemistry_toolkit._carbonyl_flow import _luche_path
    text = "C=CC(=O)CCC(=O)C=CC"
    report = octk.generate_mechanism(text,"NaBH4/CeCl3",show=False)
    assert report["steps"].path.tolist() == [1,1,2,2]
    a,b = report["candidates"].itertuples()
    with pytest.raises(ValueError,match="disagrees"):
        _luche_path(Chem.MolFromSmiles(text),a._replace(products=b.products))
    with pytest.raises(ValueError,match="mapped conjugated"):
        _luche_path(Chem.MolFromSmiles(text),a._replace(sites={**a.sites,4:b.sites[4]}))


def _case(start, key, expected, **options):
    report = predict_reaction(start, key, show=False, **options)
    assert set(report["candidates"].products) == {(Chem.CanonSmiles(s),) for s in expected}
    checks = report["audit"]["independent"]
    assert len(checks) == len(expected)
    for check in checks:
        assert check["status"] == "partial"
        assert check["atoms"] == check["charge"] == check["mechanism"] == "pass"
        assert check["electron_replay"] == "not checked"
    return report


def _reject(report, start, **changes):
    rows = report["candidates"]
    for field, value in changes.items():
        rows.at[rows.index[0], field] = value
    result = _verify(report, [Chem.MolFromSmiles(start)])[0]
    assert result["status"] == "fail"
    return result


@pytest.mark.parametrize("key", ["DMP", "Swern"])
def test_single_alcohol_bond_record_and_retained_configuration(key):
    _case("OCCC", key, ["CCC=O"])
    start = "C/C=C/[C@H](O)C[C@H](C)CC"
    report = _case(start, key, ["C/C=C/C(=O)C[C@H](C)CC"])
    assert report["audit"]["independent"][0]["stereo"] == "pass"
    for wrong in (r"C/C=C\C(=O)C[C@H](C)CC", "C/C=C/C(=O)C[C@@H](C)CC"):
        assert _reject(report, start, products=(wrong,))["stereo"] == "fail"
    _reject(report, start, products=("C/C=C/C(=O)C[C@H](C)CC",),
            changes={"bond_order_changes": [(3, 5, 1, 2)]})
    for excluded in ("OCCO", "C[13CH2]O", "CC(C)(C)O"):
        assert predict_reaction(excluded, key, show=False)["candidates"].empty


@pytest.mark.parametrize("key", ["PCC", "NaOCl/AcOH"])
def test_oxidation_tracks_single_site_isotopes_and_remote_stereo(key):
    start = "C/C=C/[C@H]([18OH])C[C@H](OC)C"
    report = _case(start, key, ["C/C=C/C(=[18O])C[C@H](OC)C"])
    check, = report["audit"]["independent"]
    assert check["isotope_positions"] == check["stereo"] == "pass"
    wrong = _reject(report, start, products=("C/C=C/C(=O)C[C@H]([18O]C)C",))
    assert wrong["isotopes"] == "pass" and wrong["isotope_positions"] == "fail"
    assert _reject(report, start, products=("C/C=C/C(=[18O])C[C@@H](OC)C",))["stereo"] == "fail"


@pytest.mark.parametrize("key,start,products", [
    ("PCC", "CC(O)CCO", ["CC(O)CC=O", "CC(=O)CCO"]),
    ("NaOCl/AcOH", "CC(O)CCO", ["CC(O)CC=O", "CC(=O)CCO"]),
    ("Luche", "C=CC(=O)CCC(=O)C=CC", ["C=CC(O)CCC(=O)C=CC", "C=CC(=O)CCC(O)C=CC"]),
    ("NaBH4", "C/C=C/C(C)=O", ["C/C=C/C(C)O", "CCCC(C)=O"]),
])
def test_swapping_competing_endpoints_keeps_inventory_but_fails_site(key, start, products):
    report = _case(start, key, products)
    assert not report["favored_groups"]
    wrong = _reject(report, start, products=report["candidates"].iloc[1].products)
    assert wrong["atoms"] == wrong["skeleton"] == "pass"
    assert wrong["mechanism"] == "fail"


@pytest.mark.parametrize("key", ["Luche", "NaBH4/CeCl3"])
def test_luche_preserves_alkene_geometry_and_both_label_positions(key):
    start = "C/C=C/[13C](=[18O])C[C@H](OC)C"
    product = "C/C=C/[13CH]([18OH])C[C@H](OC)C"
    report = _case(start, key, [product])
    check, = report["audit"]["independent"]
    assert check["isotope_positions"] == "pass" and check["stereo"] == "partial"
    for wrong in ("C/C=C/[13CH](O)C[C@H]([18O]C)C", "C/C=C/C([18OH])[13CH2][C@H](OC)C"):
        assert _reject(report, start, products=(wrong,))["isotope_positions"] == "fail"
    for wrong in (product.replace("@", "@@"), product.replace("C/", "C\\", 1)):
        assert _reject(report, start, products=(wrong,))["stereo"] == "fail"
    assert _reject(report, start, products=("CCC[13C](=[18O])C[C@H](OC)C",))["atoms"] == "pass"
    sites = report["candidates"].iloc[0].sites
    _reject(report, start, products=(product,), sites={**sites, 1: sites[2]})


@pytest.mark.parametrize("key", ["NaBH4", "LiAlH4", "DIBAL-H"])
def test_direct_ketone_checks_both_flanking_carbons(key):
    start = "CC[13C](=[18O])C"
    report = _case(start, key, ["CC[13CH]([18OH])C"])
    assert report["audit"]["independent"][0]["isotope_positions"] == "pass"
    sites = report["candidates"].iloc[0].sites
    _reject(report, start, sites={**sites, 4: sites[1]})


def test_faces_and_extent_are_distinct_from_product_preference():
    start = "CC(=O)CCC=O"
    report = _case(start, "NaBH4", ["CC(=O)CCCO", "C[C@H](O)CCC=O", "C[C@@H](O)CCC=O"],
                   enumerate_faces=True)
    assert report["favored_groups"] == [("CC(=O)CCCO",)]
    excess = _case(start, "NaBH4 (excess)", ["CC(O)CCCO"])
    _reject(excess, start, changes={"bond_order_changes": [(1, 2, 2, 1)]})


def test_shared_oxidant_keeps_sulfur_review():
    _case("CSC", "PCC", ["CS(C)=O"])
