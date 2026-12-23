import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


@pytest.mark.parametrize("donor", ["C[Li]", "C[Mg]Cl", "[Li+].C[Cu-]C", "C[Cu-]C"])
@pytest.mark.parametrize("hand,tag", [("S", "@"), ("R", "@@")])
def test_transfer_keeps_the_unattacked_epoxide_center(donor, hand, tag):
    label = f"({hand})-2-methyloxirane then H3O+"
    report = predict_reaction(donor, label)
    assert report["favored_groups"] == [(f"CC[C{tag}H](C)O",)]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["stereo"] == check["mechanism"] == "pass"
    flow = generate_mechanism(donor, label, show=False)["steps"]
    assert flow.independent_electrons.tolist() == ["pass", "pass"]
    assert "[O-:" in flow.iloc[0].mapped_after == flow.iloc[1].mapped_before


def test_transfer_distinguishes_equivalent_arms_and_new_product_symmetry():
    report = predict_reaction("C[Li]", "(R)-2-ethyloxirane then aqueous workup")
    assert report["favored_groups"] == [("CCC(O)CC",)]
    with pytest.raises(ValueError, match="Unsupported reagent"):
        predict_reaction("C[Li]", "(S)-2,2-diethyloxirane then aqueous workup")


@pytest.mark.parametrize("partner", [
    "CC[Cu-]C", "[Na+].C[Cu-]C", "OC[Li]", "CC(C)[Mg]Br", "C[Li].O", "C[Li].[Li+]",
])
def test_unsuitable_donors(partner):
    report = predict_reaction(partner, "2,2-dimethyloxirane then H3O+")
    assert report["candidates"].empty


def test_coupling_requires_symmetric_cuprate_and_dry_medium():
    label = "(iodomethyl)cyclopentane then H3O+"
    assert predict_reaction("C[Cu-]C", label)["favored_groups"] == [("CCC1CCCC1",)]
    assert predict_reaction("C[Li]", label)["candidates"].empty
    assert predict_reaction("C[Cu-]C", label, solvent="water")["candidates"].empty
    with pytest.raises(ValueError, match="Partner"):
        predict_reaction("C[Cu-]C", label, second="C[Li]")


@pytest.mark.parametrize("start,target", [
    ("CC(=O)CCCCBr", "CC(=O)CCCCC(=O)CC"),
    ("CC(=O)C[C@@H](C)CCBr", "CC(=O)C[C@@H](C)CCC(=O)CC"),
    ("CC(=O)C[C@H](C)CCBr", "CC(=O)C[C@H](C)CCC(=O)CC"),
])
def test_protection_order_and_tampered_intermediate(start, target):
    stages = "Mg/THF then propanal then H3O+ then excess water, catalytic acid then PCC"
    assert predict_reaction(start, stages)["candidates"].empty
    report = predict_reaction(start, "ethylene glycol/H+ then " + stages)
    assert report["candidates"].products.tolist() == [(Chem.CanonSmiles(target),)]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["mechanism"] == "pass"
    report["candidates"].iloc[0].changes["steps"][1]["product"] = "CC[Mg]Br"
    assert _verify(report, [Chem.MolFromSmiles(start)])[0]["mechanism"] == "fail"


def test_shorter_sequence_and_conflicting_stages():
    label = "Mg/ether then pentanal then aqueous workup"
    assert predict_reaction("CCBr", label)["candidates"].products.tolist() == [("CCCCC(O)CC",)]
    for bad in ("Mg/water then pentanal then H3O+", "Mg/ether then H3O+ then pentanal",
                "Mg/ether then pentanal then PCC", "Mg/ether then pentanal then H3O+ then unknown"):
        with pytest.raises(ValueError, match="Unsupported reagent"):
            predict_reaction("CCBr", bad)


def test_request_changes_extent_not_printed_acid():
    raw = "Substrate: CCOC(=O)CC\nReagent: H3O⁺"
    _, data = _parse_problem(raw + "\nRequest: first intermediate")
    report, text, _ = _worked_reaction(data)
    assert "H3O⁺" in text and "First intermediate only" in text
    assert report["candidates"].products.tolist() == [("CCOC(=[OH+])CC", "O")]
    assert report["steps"].independent_electrons.tolist() == ["pass"]
    assert predict_reaction("CCOC(=O)CC", "H3O⁺")["candidates"].products.tolist() == [("CCC(=O)O",)]
    with pytest.raises(ValueError):
        _parse_problem("Substrate: CC=O\nReagent:")


def test_magnesium_faces_survive_unmasking_without_assigning_remote_centers():
    label = "ethylene glycol/H+ then Mg/ether then propanal then H3O+ then excess water, catalytic acid"
    start = "CC(=O)CC(C)CCBr"
    expected = {Chem.CanonSmiles(f"CC(=O)CC(C)CC[C{tag}H](O)CC") for tag in ("@", "@@")}
    for substrate in (start, "BrCCC(C)CC(C)=O"):
        r = predict_reaction(substrate, label, enumerate_faces=True)
        assert {s for s, in r["candidates"].products} == expected
        assert all(x["unassigned"] == 1 for x in r["audit"]["independent"])
        paths = r["candidates"].changes.tolist()
        paths[0]["steps"][-2]["product"] = paths[1]["steps"][-2]["product"]
        assert _verify(r, [Chem.MolFromSmiles(substrate)])[0]["mechanism"] == "fail"
    symmetric = predict_reaction("CCBr", "Mg/THF then propanal then water", enumerate_faces=True)
    assert symmetric["candidates"].products.tolist() == [("CCC(O)CC",)]
    oxidized = predict_reaction(start, label + " then PCC", enumerate_faces=True)
    assert len(oxidized["candidates"]) == 1


def test_hemiacetal_remote_oh_and_amine_trapping():
    for start in ("O=CC[C@@H](O)CCO", "OCC[C@H](O)CC=O"):
        r = predict_reaction(start, "catalytic acid", enumerate_faces=True)
        assert len(r["favored_groups"]) == 2
        assert all(x["stereo"] == "pass" for x in r["audit"]["independent"])
        steps = generate_mechanism(start, "catalytic acid", enumerate_faces=True, show=False)["steps"]
        assert steps.independent_electrons.tolist() == ["pass"] * 6
    assert predict_reaction("CCC(N)=O", "HCl, water, heat")["favored_groups"] == [("CCC(=O)O",)]
    assert not predict_reaction("CCC(N)=O", "H3O+")["favored_groups"]
