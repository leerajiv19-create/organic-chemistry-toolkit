"""One-step products retain the charge, atoms and coproducts of the event."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._ionic_event import _endpoint


@pytest.mark.parametrize("start,label,expected", [
    ("CCC[SH2+]", "methanol", "CCCS.C[OH2+]"),
    ("CC[OH2+]", "water", "CCO.[OH3+]"),
    ("C[O+](C)C", "HC≡C−", "C#CC.COC"),
    ("C[NH+]=C1CCCCC1", "AlH4−", "CNC1CCCCC1"),
    ("C[CH+]CCC", "water", "CC([OH2+])CCC"),
    ("CCC[CH+]C", "HOAc", "CCCC(C)OC(C)=[OH+]"),
    ("CCC=[N+](C)C", "[Na+].[C-]#C", "CCC(C#C)N(C)C"),
    ("CCOC(C)=O", "⁻OH", "CCOC(C)([O-])O"),
])
def test_one_event_not_worked_up(start, label, expected):
    report = predict_reaction(start, label)
    row, = report["candidates"].itertuples()
    assert row.products == tuple(Chem.CanonSmiles(expected).split("."))
    assert not report["favored_groups"] and not report["excluded"]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["mechanism"] == "pass"
    assert generate_mechanism(start, label, show=False)["steps"].independent_electrons.tolist() == ["pass"]
    mol = Chem.MolFromSmiles(start)
    for bad in (row._replace(products=("CC",)), row._replace(sites={}),
                row._replace(changes={**row.changes, "coproducts": ("O",)})):
        assert _endpoint(mol, bad, report["reagent"])[0] is None


@pytest.mark.parametrize("hand", ["@", "@@"])
def test_lactone_addition_and_full_cleavage_are_distinct(hand):
    start = f"C[C{hand}H]1COC(=O)CC1"
    expected = {Chem.CanonSmiles(f"C[C{hand}H]1CO[C{face}]([O-])(O)CC1") for face in ("@", "@@")}
    for label in ("⁻OH", "HO⁻", "[OH-]", "hydroxide (first addition)"):
        r = predict_reaction(start, label, enumerate_faces=True)
        assert {s for s, in r["candidates"].products} == expected
        assert not r["favored_groups"]
        flow = generate_mechanism(start, label, enumerate_faces=True, show=False)
        assert flow["steps"].independent_electrons.tolist() == ["pass", "pass"]
    full = generate_mechanism(start, "NaOH/H2O (excess)", show=False)
    assert len(full["steps"]) == 3
    # The ring digit precedes the CH2O arm in the original neighbor order.
    assert full["candidates"].products.tolist() == [(Chem.CanonSmiles(f"C[C{hand}H](CCC(=O)[O-])CO"), "[Na+]")]


@pytest.mark.parametrize("donor,group", [("AlH4-", ""), ("H–C≡C−", "(C#C)")])
def test_planar_iminium_both_faces_keep_remote_hand(donor, group):
    start = "C[C@H](CC)CC(C)=[N+](C)C"
    expected = {Chem.CanonSmiles(f"C[C@H](CC)C[C{tag}{'' if group else 'H'}](C){group}N(C)C")
                for tag in ("@", "@@")}
    for s in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 6, randomSeed=101):
        rows = predict_reaction(s, donor, enumerate_faces=True)["candidates"]
        assert {p for p, in rows.products} == expected
        flow = generate_mechanism(s, donor, enumerate_faces=True, show=False)["steps"]
        assert flow.independent_electrons.tolist() == ["pass", "pass"]


def test_acid_carbonyl_attack_preserves_the_proton_site():
    flow = generate_mechanism("C[CH+]CC", "acetic acid", show=False)["steps"]
    initial, final = (Chem.MolFromSmiles(s) for s in (flow.mapped_before.iloc[0], flow.mapped_after.iloc[0]))
    oxygen = next(a.GetAtomMapNum() for a in initial.GetAtoms() if a.GetAtomicNum() == 8 and a.GetTotalNumHs())
    protonated, = [a for a in final.GetAtoms() if a.GetFormalCharge()]
    assert protonated.GetAtomMapNum() == oxygen and protonated.GetTotalNumHs() == 1
    assert protonated.GetBonds()[0].GetBondType() == Chem.BondType.DOUBLE


@pytest.mark.parametrize("start,donor", [
    ("CC=O", "AlH4-"), ("C[NH+]=CC.O", "AlH4-"), ("C[CH+]CCO", "tetrahydridoaluminate"),
    ("CC[O+](CC)CC", "HC≡C−"), ("C=C[CH+]C", "tetrahydridoaluminate"),
    ("C[CH+]C[CH+]C", "AlH4-"), ("C[13CH+]CC", "tetrahydridoaluminate"),
])
def test_no_unsupported_ionic_shortcut(start, donor):
    assert predict_reaction(start, donor)["candidates"].empty
