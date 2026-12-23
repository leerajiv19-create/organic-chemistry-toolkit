"""Protection, spectator masks and opening geometry under changed conditions."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("key,alcohol", [("MeOH/H+", "CO"), ("EtOH/H+", "CCO")])
@pytest.mark.parametrize("start", ["CC[C@H](C)CC=O", "CCC(=O)c1ccccc1", "O=C1CCCCC1"])
def test_dialkyl_protection_round_trip(start, key, alcohol):
    forward = octk.generate_mechanism(start, key, show=False)
    (mask,), = forward["candidates"].products
    reverse = octk.generate_mechanism(mask, "H2O/H+", "water", show=False)
    expected = (Chem.CanonSmiles(start), alcohol, alcohol)
    assert reverse["candidates"].products.tolist() == [expected]
    for report in (forward, reverse):
        assert report["steps"].independent_electrons.tolist() == ["pass"] * 7
    aqueous = octk.predict_reaction(mask, "H2O/H+", "water")
    assert aqueous["favored_groups"] == [expected]
    check, = aqueous["audit"]["independent"]
    assert check["net_balance"] == check["mechanism"] == "pass"
    implicit = octk.predict_reaction(mask, "H2O/H+")
    assert implicit["candidates"].iloc[0].changes["coproducts"] == (alcohol, alcohol, "[OH3+]")
    assert implicit["audit"]["independent"][0]["mechanism"] == "pass"


@pytest.mark.parametrize("key", ["EtOH/H+", "MeOH/H+"])
def test_initial_access_does_not_rank_isolated_acetals(key):
    result = octk.predict_reaction("O=CCCCC(=O)CC", key)
    assert len(result["candidates"]) == 2 and not result["favored_groups"]
    assert any("Initial alcohol addition" in note for note in result["notes"])
    branched = octk.predict_reaction("O=CC(C)CCC(=O)CC", key)
    assert not any("Initial alcohol addition" in note for note in branched["notes"])
    assert not octk.predict_reaction("CCOC(OCC)(OCC)CC", "H2O/H+")["favored_groups"]


@pytest.mark.parametrize("mask", ["C(OC)OC", "C(OCC)OCC", "C1OCCO1", "C1(C)OCCO1"])
@pytest.mark.parametrize("key", ["NaBH4", "NaBH4 (excess)"])
def test_borohydride_preserves_acetal_without_face_preference(mask, key):
    start = "CC(=O)CCC" + mask
    report = octk.predict_reaction(start, key, "EtOH", enumerate_faces=True)
    assert set(report["favored_groups"]) == {
        (Chem.CanonSmiles(f"C[C{tag}H](O)CCC" + mask),) for tag in ("@", "@@")}
    assert report["favored"] is None
    assert len(report["carbonyl_selectivity"]["retained_acetals"]) == 1
    assert not octk.predict_reaction(start, key, "EtOH", temperature=80)["favored_groups"]


@pytest.mark.parametrize("other", ["C(OC)O", "C(OC)(OC)OC", "C1OCC1", "C(OC)OC.O"])
def test_no_mask_assumption_for_nonstandard_groups(other):
    result = octk.predict_reaction("CC(=O)CCC" + other, "NaBH4", "EtOH")
    assert not result["carbonyl_selectivity"]["retained_acetals"]
    assert not result["favored_groups"]


def test_tethered_opening_preserves_geometry_and_rejects_wrong_alkene():
    start = "O1CC=C[C@H]2CCO[C@@H]12"
    mol = Chem.MolFromSmiles(start)
    for text in (start, Chem.MolToSmiles(mol, rootedAtAtom=5, canonical=False)):
        report = octk.predict_reaction(text, "H2O/H+")
        frame = report["candidates"]
        idx, = frame.index[frame.template == "tethered acetal hydrolysis"]
        assert not report["favored_groups"] and "alkene hydration" in frame.template.values
        check = report["audit"]["independent"][idx]
        assert check["mechanism"] == check["net_balance"] == check["stereo"] == "pass"
        replay = octk.generate_mechanism(text, "H2O/H+", show=False)["steps"]
        assert replay[replay.path == idx + 1].independent_electrons.tolist() == ["pass"] * 7
        product, = frame.at[idx, "products"]
        assert "/" in product
        frame.at[idx, "products"] = (product.replace("/", "\\", 1),)
        assert _verify(report, [Chem.MolFromSmiles(text)])[idx]["stereo"] == "fail"


def test_tethered_ketal_has_no_separate_glycol_or_duplicate():
    result = octk.generate_mechanism("C1COC2(C)OCCC2C1", "H2O/H+", "water", show=False)
    assert result["candidates"].products.tolist() == [("CC(=O)C(CCO)CCCO",)]
    assert len(result["steps"]) == 7
