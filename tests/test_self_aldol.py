import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify
from organic_chemistry_toolkit._self_aldol import _path

ADD = "self-aldol addition"
DRY = "self-aldol condensation"


@pytest.mark.parametrize("start,aldol,alkene", [
    ("CC=O", "CC(O)CC=O", "CC=CC=O"),
    ("CCC=O", "CCC(O)C(C)C=O", "CCC=C(C)C=O"),
    ("O=CCC", "CCC(O)C(C)C=O", "CCC=C(C)C=O"),
    ("CCCC=O", "CCCC(O)C(CC)C=O", "CCCC=C(CC)C=O"),
    ("CC(C)=O", "CC(=O)CC(O)(C)C", "CC(=O)C=C(C)C"),
    ("CCC(=O)CC", "CCC(=O)C(C)C(O)(CC)CC", "CCC(=O)C(C)=C(CC)CC"),
])
@pytest.mark.parametrize("label", [ADD, DRY, "NaOH, heat"])
def test_two_copy_replay(start, aldol, alkene, label):
    dry = label != ADD
    expected = Chem.CanonSmiles(alkene if dry else aldol)
    report = kit.predict_reaction(start, label)
    assert report["reagent"] == (DRY if dry else ADD)
    assert not report["favored_groups"] and not report["minor_groups"] and not report["excluded"]
    row, = report["candidates"].itertuples()
    assert row.products == (expected,) and row.rank == "unranked"
    check, = report["audit"]["independent"]
    assert all(check[k] == "pass" for k in ("atoms", "net_balance", "mechanism", "charge", "skeleton"))
    steps = kit.generate_mechanism(start, label, show=False)["steps"]
    assert len(steps) == (5 if dry else 3)
    assert steps.independent_electrons.eq("pass").all() and steps.verified.all()
    assert steps.charge.eq(-1).all() and steps.electrons.nunique() == 1
    assert steps.mapped_before.tolist()[1:] == steps.mapped_after.tolist()[:-1]
    assert sorted(Chem.CanonSmiles(steps.before.iloc[0]).split(".")) == sorted(
        [Chem.CanonSmiles(start)] * 2 + ["[OH-]"])
    assert sorted(Chem.CanonSmiles(steps.after.iloc[2]).split(".")) == sorted(
        [Chem.CanonSmiles(aldol), "[OH-]"])
    assert sorted(Chem.CanonSmiles(steps.after.iloc[-1]).split(".")) == sorted(
        [expected, "[OH-]"] + (["O"] if dry else []))
    parser = Chem.SmilesParserParams()
    parser.removeHs = False
    def mapped(text):
        mol = Chem.MolFromSmiles(text, parser)
        tags = {a.GetAtomMapNum(): a for a in mol.GetAtoms()}
        assert len(tags) == mol.GetNumAtoms() and 0 not in tags
        return tags
    initial = mapped(steps.mapped_before.iloc[0])
    final = mapped(steps.mapped_after.iloc[-1])
    assert initial.keys() == final.keys()
    n = Chem.MolFromSmiles(start).GetNumAtoms()
    oxygen = n + row.sites[5][1] + 1
    base = 2 * n + 1
    assert final[oxygen].GetFormalCharge() == (-1 if dry else 0)
    assert final[base].GetFormalCharge() == (0 if dry else -1)
    if dry:
        donor = initial[row.sites[1][1] + 1]
        alpha_h = {a.GetAtomMapNum() for a in donor.GetNeighbors() if a.GetAtomicNum() == 1}
        water_h = {a.GetAtomMapNum() for a in final[base].GetNeighbors()}
        assert len(water_h) == 2 and water_h <= alpha_h


@pytest.mark.parametrize("start", ["C=O", "CC(C)C=O", "CCC(C)=O", "CC(O)CC=O", "C=CC=O",
                                   "C1CCCCC1=O", "O=CCCCCC=O", "CC=O.CCC=O", "[13CH3]C=O"])
def test_abstain(start):
    for label in (ADD, DRY):
        assert kit.predict_reaction(start, label)["candidates"].empty
    try:
        report = kit.predict_reaction(start, "NaOH, heat")
    except ValueError as exc:
        assert "Unsupported reagent" in str(exc)
    else:
        assert report["reagent"] not in (ADD, DRY)


def test_condition_boundaries():
    assert kit.predict_reaction("CC=O", "NaOH")["reagent"] == "NaOH"
    assert kit.predict_reaction("CC=O", DRY, solvent="THF")["candidates"].empty
    assert kit.predict_reaction("CC=O", DRY, temperature=0)["candidates"].empty
    for condition in ("KOH, heat", "NaOH/H2O, heat", "H2O, KOH, Δ"):
        assert kit.predict_reaction("CC=O", condition)["reagent"] == DRY
    assert kit.predict_reaction("O=CCCCCC=O", "base")["reagent"] == "intramolecular aldol"
    for label in (ADD, DRY, "NaOH, heat"):
        with pytest.raises(ValueError):
            kit.predict_reaction("CC=O", label, second="CCC=O")
    filtered = kit.predict_reaction("CCC=O", DRY, product_formula="C6H10O", enumerate_faces=True)
    assert not filtered["favored_groups"] and filtered["audit"]["independent"][0]["unassigned"] == 1


def test_reject_wrong_copy():
    report = kit.predict_reaction("CC=O", ADD)
    row, = report["candidates"].itertuples()
    row.sites[4] = row.sites[2]
    m = Chem.MolFromSmiles("CC=O")
    with pytest.raises(ValueError, match="sites"):
        _path(m, ADD, row)
    assert _verify(report, [m])[0]["mechanism"] == "fail"
