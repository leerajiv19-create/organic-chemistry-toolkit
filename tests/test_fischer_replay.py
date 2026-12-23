"""Acyl oxygen provenance and catalyst bookkeeping in both directions."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


def _mapped(smiles):
    options = Chem.SmilesParserParams()
    options.removeHs = False
    mol = Chem.MolFromSmiles(smiles, options)
    atoms = {a.GetAtomMapNum(): a for a in mol.GetAtoms()}
    assert 0 not in atoms and len(atoms) == mol.GetNumAtoms()
    return atoms


@pytest.mark.parametrize("source, conditions, profile, product, detached", [
    ("CC(=O)O", "EtOH, H+, heat", "EtOH/H+", "CCOC(C)=O", "O"),
    ("CC(=O)O", "EtOH, H2SO4, heat", "EtOH/H+", "CCOC(C)=O", "O"),
    ("CC(=O)O", "H2SO4, EtOH, reflux", "EtOH/H+", "CCOC(C)=O", "O"),
    ("CC(=O)[18OH]", "MeOH/H+", "MeOH/H+", "COC(C)=O", "[18OH2]"),
    ("O=C(O)C[C@H](C)CC", "EtOH/H+", "EtOH/H+", "CCOC(=O)C[C@H](C)CC", "O"),
    ("CCOC(C)=O", "H3O+, heat", "H2O/H+", "CC(=O)O", "CCO"),
    ("CC[18O]C(C)=O", "H2SO4, H2O, heat", "H2O/H+", "CC(=O)O", "CC[18OH]"),
    ("CC(=O)O[C@@H](C)CC", "H2O/H+", "H2O/H+", "CC(=O)O", "O[C@@H](C)CC"),
])
def test_reversible_acyl_exchange(source, conditions, profile, product, detached):
    report = predict_reaction(source, conditions)
    assert report["reagent"] == profile
    row, = report["candidates"].itertuples()
    assert row.products == (Chem.CanonSmiles(product),)
    assert sorted(row.changes["coproducts"]) == sorted([Chem.CanonSmiles(detached), "[OH3+]"])
    evidence, = report["audit"]["independent"]
    for field in ("mechanism", "atoms", "charge", "isotopes", "skeleton", "net_balance"):
        assert evidence[field] == "pass"
    if "@" in product:
        assert evidence["stereo"] == "pass"
    steps = generate_mechanism(source, conditions, show=False)["steps"]
    assert len(steps) == 6 and steps.verified.all()
    assert set(steps.independent_electrons) == {"pass"}
    assert steps.mapped_before.tolist()[1:] == steps.mapped_after.tolist()[:-1]
    start = _mapped(steps.mapped_before.iloc[0])
    end = _mapped(steps.mapped_after.iloc[-1])
    assert start.keys() == end.keys()
    acid, = [i for i, a in start.items() if a.GetFormalCharge() == 1]
    assert end[acid].GetFormalCharge() == 1 and end[acid].GetDegree() == 3
    carbon, carbonyl, leaving = (i + 1 for i in row.changes["acyl_exchange"])
    incoming = Chem.MolFromSmiles(source).GetNumAtoms() + 1
    assert carbon in {a.GetAtomMapNum() for a in end[incoming].GetNeighbors()}
    assert carbon not in {a.GetAtomMapNum() for a in end[leaving].GetNeighbors()}
    for step, donor, acceptor in [(0, acid, carbonyl), (2, incoming, acid),
                                  (3, acid, leaving), (5, carbonyl, acid)]:
        before = _mapped(steps.mapped_before.iloc[step])
        after = _mapped(steps.mapped_after.iloc[step])
        moved, = [i for i, atom in before.items() if atom.GetAtomicNum() == 1
                  and atom.GetNeighbors()[0].GetAtomMapNum() != after[i].GetNeighbors()[0].GetAtomMapNum()]
        assert before[moved].GetNeighbors()[0].GetAtomMapNum() == donor
        assert after[moved].GetNeighbors()[0].GetAtomMapNum() == acceptor


def test_balanced_wrong_alcohol_is_not_independent_confirmation():
    source = "CC(=O)OCCC"
    report = predict_reaction(source, "H3O+, heat")
    report["candidates"].iloc[0].changes["coproducts"] = ("CC(C)O", "[OH3+]")
    evidence, = _verify(report, [Chem.MolFromSmiles(source)])
    assert evidence["net_balance"] == "pass"
    assert evidence["mechanism"] == "fail"


def test_wrong_carbonyl_site_fails_even_with_correct_formula():
    report = predict_reaction("CC(=O)O", "EtOH/H+")
    report["candidates"].iloc[0].changes["acyl_exchange"] = (0, 2, 3)
    evidence, = _verify(report, [Chem.MolFromSmiles("CC(=O)O")])
    assert evidence["net_balance"] == "pass"
    assert evidence["mechanism"] == "fail"


def test_ethanol_acetal_and_beta_keto_workup_remain_distinct():
    acetal = generate_mechanism("CC=O", "EtOH/H+", show=False)
    assert acetal["candidates"].iloc[0].products == ("CCOC(C)OCC",)
    assert acetal["steps"].independent_electrons.tolist() == ["pass"] * 7
    assert predict_reaction("CC(=O)CC(=O)OCC", "H3O+, heat")["reagent"] == "H3O+, heat (beta-keto ester)"
    assert predict_reaction("CC(=O)O", "EtOH/H+", solvent="water")["candidates"].empty


def test_illustrated_fischer_panels_follow_generated_solvent_relay():
    from organic_chemistry_toolkit import mechanism_library

    steps = generate_mechanism("CC(=O)O", "MeOH/H+", show=False)["steps"]
    panels = mechanism_library["Fischer esterification"]
    assert [Chem.CanonSmiles(p["smiles"]) for p in panels] == [
        Chem.CanonSmiles(s) for s in [*steps.before, steps.after.iloc[-1]]]


def test_heat_conflicts_are_stage_local():
    from organic_chemistry_toolkit._condition_stages import _temperature

    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CC(=O)O", "EtOH, H+, heat, 0 °C")
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CC(=O)O", "H2SO4, EtOH, reflux", temperature=10)
    assert _temperature("1. NaNO2, HCl, 0 °C 2. H2O, heat", None)[1] == 0
