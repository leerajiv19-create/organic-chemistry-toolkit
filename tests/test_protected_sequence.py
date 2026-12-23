import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._sequence_engine import _EXAMPLES, _simulate_sequence


@pytest.mark.parametrize("label", [
    "(i) EtMgBr (ii) water", "1. EtMgBr 2. water", "EtMgBr followed by water",
    "EtMgBr → water", "EtMgBr; water", "EtMgBr/H3O+",
])
def test_explicit_workup_in_one_sequence_entry(label):
    path, = _simulate_sequence("C=O", [label])["branches"]
    assert path["status"] == "complete" and path["products"] == ["CCCO"]
    pending, = _simulate_sequence("C=O", ["EtMgBr"])["branches"]
    assert pending["status"] == "needs workup" and pending["products"] == ["CCC[O-]"]


@pytest.mark.parametrize("hand", ["@", "@@"])
def test_isolated_stage_replay_resolves_both_new_faces(hand):
    start, stages = _EXAMPLES["Protect OH and extend an alkene"]
    start = start.replace("@", hand)
    report = _simulate_sequence(start, stages)
    assert not report["truncated"]
    assert {tuple(p["products"]) for p in report["branches"]} == {
        (Chem.CanonSmiles(f"C[C{hand}H](O)CC[C{face}H](O)CC"),) for face in ("@", "@@")}
    for path in report["branches"]:
        assert path["status"] == "complete"
        protected, epoxide, opened, free = path["history"]
        assert all("[Si]" in e["products"][0] for e in (protected, epoxide, opened))
        assert "[Si]" not in free["products"][0]
        g = generate_mechanism(epoxide["products"][0], "MeMgBr then water", show=False)
        assert g["steps"].independent_electrons.tolist() == ["pass", "pass"]
        assert g["candidates"].products.tolist() == [tuple(opened["products"])]
        check, = predict_reaction(epoxide["products"][0], "MeMgBr then water")["audit"]["independent"]
        assert check["net_balance"] == check["stereo"] == "pass"


@pytest.mark.parametrize("substrate", [
    "OCCC1CO1", "C[Si](C)(C)OCCC1CO1", "CC(C)(C)[Si](C)(C)OCC1CO1",
    "CC(C)(C)[Si](C)(C)OCCC(O)C1CO1", "CC(C)(C)[Si](C)(C)OCCC1CO1.CCO",
])
def test_protection_does_not_excuse_protic_or_unrecognized_groups(substrate):
    assert predict_reaction(substrate, "EtMgBr then water")["candidates"].empty
