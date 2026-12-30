"""Acid-catalyzed aldimine replay: S18 14b and scope controls."""

from collections import Counter

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._imine_flow import _imine_path
from organic_chemistry_toolkit.prediction import predict_reaction


def _rows(substrate, partner):
    report = predict_reaction(substrate, "primary amine/H+", second=partner)
    return list(report["candidates"].itertuples())


def test_butanal_methylamine_balanced_paths():
    rows = _rows("CCCC=O", "CN")
    assert {r.products for r in rows} == {("CCC/C=N/C",), ("CCC/C=N\\C",)}
    for row in rows:
        assert row.rank == "unranked"
        steps = _imine_path(Chem.MolFromSmiles("CCCC=O"), Chem.MolFromSmiles("CN"), row)
        assert len(steps) == 6
        states = [steps[0][1]] + [step[-1] for step in steps]
        for state in states:
            assert Chem.GetFormalCharge(state) == 1
            assert Counter(a.GetSymbol() for a in Chem.AddHs(state).GetAtoms()) == Counter(
                C=5, H=16, N=1, O=2
            )
            assert not any(a.GetNumRadicalElectrons() for a in state.GetAtoms())
        # Carbonyl oxygen, amine nitrogen and shuttle oxygen, in stable input order.
        assert [tuple(s.GetAtomWithIdx(i).GetFormalCharge() for i in (4, 6, 7)) for s in states] == [
            (0, 0, 1), (-1, 1, 1), (0, 1, 0), (0, 0, 1), (1, 0, 0), (0, 1, 0), (0, 0, 1)
        ]
        for i, donor, base in [(1, 7, 4), (2, 6, 7), (3, 7, 4), (5, 6, 7)]:
            _, before, moves, after = steps[i]
            h = moves[0][1][1]
            assert before.GetAtomWithIdx(h).GetAtomicNum() == 1
            assert before.GetBondBetweenAtoms(donor, h) and after.GetBondBetweenAtoms(base, h)
            assert [(s, t) for s, t, _ in moves] == [(base, (base, h)), ((donor, h), donor)]
        assert states[-1].GetAtomWithIdx(4).GetTotalNumHs(includeNeighbors=True) == 2
        assert all(s.GetBondBetweenAtoms(3, 6).GetBondType() == Chem.BondType.DOUBLE
                   for s in states[-2:])
        assert sorted(Chem.MolToSmiles(Chem.RemoveHs(states[-1])).split(".")) == sorted(
            [row.products[0], "O", "[OH3+]"]
        )


def test_reordered_atoms_and_different_primary_amine():
    rows = _rows("O=CC", "NCC")
    assert {r.products for r in rows} == {("C/C=N/CC",), ("C/C=N\\CC",)}
    for row in rows:
        steps = _imine_path(Chem.MolFromSmiles("O=CC"), Chem.MolFromSmiles("NCC"), row)
        assert steps[-1][-1].GetBondBetweenAtoms(1, 3).GetBondType() == Chem.BondType.DOUBLE


@pytest.mark.parametrize("substrate, partner", [
    ("CC(C)=O", "CN"), ("C=O", "CN"), ("O=CCC=O", "CN"), ("C=CC=O", "CN"),
    ("CCCC=O", "CNC"), ("CCCC=O", "NC=O"), ("CCCC=O", "NCCN"),
    ("CCCC=O", "C[NH3+]"), ("CCCC=O", "CN.O"), ("CCCC=O", None),
])
def test_reject_incompatible_inputs(substrate, partner):
    row = _rows("CCCC=O", "CN")[0]
    with pytest.raises(ValueError, match="requires"):
        _imine_path(Chem.MolFromSmiles(substrate), Chem.MolFromSmiles(partner) if partner else None, row)


def test_reject_other_product_even_with_matching_sites():
    row = _rows("CCCC=O", "CN")[0]._replace(products=("C/C=N/CC",))
    with pytest.raises(ValueError, match="products differ"):
        _imine_path(Chem.MolFromSmiles("CCCC=O"), Chem.MolFromSmiles("CN"), row)


def test_nitrogen_label_survives_both_imine_geometries():
    import organic_chemistry_toolkit as octk

    report = octk.generate_mechanism("CC=O", "primary amine/H+", second="C[15NH2]", show=False)
    steps = report["steps"]
    assert steps.groupby("path").size().tolist() == [6, 6]
    assert steps.verified.all() and steps.independent_electrons.eq("pass").all()
    for step in steps.itertuples():
        assert step.before.count("[15N") == step.after.count("[15N") == 1
        assert octk.check_balance(step.before.split("."), step.after.split("."),
                                  isotope_aware=True)["balanced"]
    products = {r"C/C=[15N]\C", "C/C=[15N]/C"}
    assert set(report["candidates"].products) == {(s,) for s in products}
    assert {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in steps[steps.step == 6].after} == {
        f"{s}.O.[OH3+]" for s in products}
    row = _rows("CC=O", "CN")[0]
    with pytest.raises(ValueError, match="products differ"):
        _imine_path(Chem.MolFromSmiles("CC=O"), Chem.MolFromSmiles("C[15NH2]"), row)
