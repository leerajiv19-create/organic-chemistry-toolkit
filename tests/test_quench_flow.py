"""Net proton and deuteron transfers with explicit atom tracking."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import electron_flow


@pytest.mark.parametrize("substrate,expected,halide", [
    ("CC(C)CC[Mg]Br", "CC(C)CC[2H]", "Br"),
    ("Cl[Mg]CC", "CC[2H]", "Cl"),
    ("C[Mg]I", "C[2H]", "I"),
    ("CC[C@H](C)C[Mg]Br", "CC[C@H](C)C[2H]", "Br"),
])
def test_quench_tracks_both_deuteriums_and_magnesium(monkeypatch, substrate, expected, halide):
    frames = []
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda mol, *args, **kw: frames.append(mol))
    report = electron_flow.generate_mechanism(substrate, "D₂O", "THF")
    assert report["status"] == "unranked"
    step, = report["steps"].itertuples()
    assert step.verified and step.electrons_per_arrow == 2 and step.charge == 0
    before, after = frames
    assert Chem.MolToSmiles(after) == step.after
    assert [(a.GetAtomicNum(), a.GetIsotope()) for a in before.GetAtoms()] == [
        (a.GetAtomicNum(), a.GetIsotope()) for a in after.GetAtoms()]
    carbon, mg = before.GetSubstructMatch(Chem.MolFromSmarts("[#6]-[Mg]"))
    d, other = [a.GetIdx() for a in before.GetAtoms() if a.GetIsotope() == 2]
    oxygen = before.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx()
    assert step.transfers == [((carbon, mg), (carbon, d)), ((oxygen, d), oxygen)]
    assert after.GetBondBetweenAtoms(carbon, d) and after.GetBondBetweenAtoms(oxygen, other)
    assert sorted(step.after.split(".")) == sorted(map(Chem.CanonSmiles, [
        expected, "[2H][O-]", f"[Mg+]{halide}"]))


def test_quench_formula_filter_counts_only_organic_product():
    for formula, count in [("C5H11D", 1), ("C5H12", 0)]:
        report = electron_flow.generate_mechanism("CC(C)CC[Mg]Br", "D2O", product_formula=formula, show=False)
        assert len(report["steps"]) == count


def test_terminal_alkyne_proton_ends_on_amide():
    report = electron_flow.generate_mechanism("CC#C", "NaNH2", "liquid ammonia", show=False)
    step, = report["steps"].itertuples()
    assert step.verified and step.charge == -1
    assert step.transfers == [(3, (3, 4)), ((2, 4), 2)]
    assert Chem.CanonSmiles(step.after) == Chem.CanonSmiles("CC#[C-].N")


@pytest.mark.parametrize("substrate,reagent,medium", [
    ("CCBr", "D2O", ""), ("CC(C)[Mg]Br", "D2O", ""), ("CC[Mg]Cl", "D2O", "water"),
    ("OCC[Mg]Br", "D2O", ""), ("CC#CC", "NaNH2", ""), ("CC#C", "NaNH2", "MeOH"),
    ("C#CCC#C", "NaNH2", ""), ("OCC#C", "NaNH2", ""), ("CC#C", "NaNH2", "D2O"),
])
def test_no_unsupported_replay(substrate, reagent, medium):
    result = electron_flow.generate_mechanism(substrate, reagent, medium, show=False)
    assert result["status"] == "no mechanism" and result["steps"].empty
