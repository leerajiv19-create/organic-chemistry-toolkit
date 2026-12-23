"""Public entry points: distinguish the immediate adduct from isolated products."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("ester", ["C", "CC", "CCC"])
def test_unquenched_malonate(ester):
    donor = f"{ester}OC(=O)[CH-]C(=O)O{ester}"
    report = kit.predict_reaction(donor, "butanal", enumerate_faces=True)
    assert not report["favored_groups"]
    assert set(report["candidates"].products) == {
        (Chem.CanonSmiles(f"CCC[C{tag}H]([O-])C(C(=O)O{ester})C(=O)O{ester}"),)
        for tag in ("@", "@@")}
    flow = kit.generate_mechanism(donor, "butanal", enumerate_faces=True, show=False)
    steps = flow["steps"]
    assert len(steps) == steps.mapped_after.nunique() == 2
    assert steps.independent_electrons.eq("pass").all()
    assert kit.predict_reaction(donor, "butanal", solvent="water")["candidates"].empty
    assert kit.predict_reaction("CC(C)=O", "malonate anion addition", second=donor)["candidates"].empty


@pytest.mark.parametrize("substrate,acid", [
    ("O=C(O)CC(=O)O", "CC(=O)O"),
    ("CCCC(C(=O)O)C(=O)O", "CCCCC(=O)O"),
    ("CC[C@H](C)CC(C(=O)O)C(=O)O", "CC[C@H](C)CCC(=O)O"),
])
def test_single_thermal_loss(substrate, acid):
    report = kit.predict_reaction(substrate, "heat")
    assert report["favored_groups"] == [(Chem.CanonSmiles(acid), "O=C=O")]
    assert report["audit"]["independent"][0]["net_balance"] == "pass"
    report["candidates"].at[0, "products"] = (acid,)
    assert _verify(report, [Chem.MolFromSmiles(substrate)])[0]["net_balance"] == "fail"
    assert kit.predict_reaction(substrate, "heat", temperature=20)["candidates"].empty


@pytest.mark.parametrize("substrate", [
    "O=C(O)CCC(=O)O", "COC(=O)CC(=O)OC", "O=C(O)C(C(=O)O)C(C(=O)O)C(=O)O",
])
def test_unactivated_protected_or_ambiguous_acids(substrate):
    assert kit.predict_reaction(substrate, "heat (malonic acid)")["candidates"].empty


def test_enamine_order_and_ledger():
    source = "C1CCCN1C1=CCCC1"
    label = "butanoyl chloride then hot aqueous acid"
    r = kit.predict_reaction(source, label, enumerate_faces=True)
    assert len(r["candidates"]) == 2 and not r["favored_groups"]
    assert all(len(p) == 2 and "C1CC[NH2+]C1" in p for p in r["candidates"].products)
    assert all(v["net_balance"] == v["stereo"] == "pass" for v in r["audit"]["independent"])
    assert kit.predict_reaction(source, label, solvent="water")["candidates"].empty
    with pytest.raises(ValueError):
        kit.predict_reaction(source, label, second="CC(=O)Cl")


def test_isolated_vs_conjugated_ester():
    assert kit.predict_reaction("C=CCCC(=O)OC", "LiAlH4")["favored_groups"] == [("C=CCCCO", "CO")]
    assert not kit.predict_reaction("C=CC(=O)OC", "LiAlH4")["favored_groups"]


def test_benzyl_transfer_to_terminal_epoxide():
    r = kit.predict_reaction("C1OC1", "alkyl metal then aqueous workup", second="Cl[Mg]Cc1ccccc1")
    assert r["favored_groups"] == [("OCCCc1ccccc1",)]
    assert kit.predict_reaction("C1OC1", "alkyl metal then aqueous workup",
                                second="Cl[Mg]Cc1ccc(O)cc1")["candidates"].empty
