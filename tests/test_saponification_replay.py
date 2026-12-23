import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._ester_hydrolysis import _path


def test_alkoxy_label_and_attacking_hydrogen_through_each_intermediate():
    substrate = "CC(=O)[18O][C@H](C)CC"
    row = predict_reaction(substrate, "NaOH", "water")["candidates"].iloc[0]
    steps = _path(Chem.MolFromSmiles(substrate), row)
    assert [Chem.MolToSmiles(Chem.RemoveHs(after)) for _, _, _, after in steps] == [
        Chem.CanonSmiles("CC([O-])(O)[18O][C@H](C)CC.[Na+]"),
        Chem.CanonSmiles("CC(=O)O.[18O-][C@H](C)CC.[Na+]"),
        Chem.CanonSmiles("CC(=O)[O-].[18OH][C@H](C)CC.[Na+]"),
    ]
    start = steps[0][1]
    h = next(a for a in start.GetAtoms() if a.GetAtomicNum() == 1)
    oh = h.GetNeighbors()[0].GetIdx()
    assert start.GetAtomWithIdx(oh).GetFormalCharge() == -1
    assert [after.GetAtomWithIdx(h.GetIdx()).GetNeighbors()[0].GetIdx()
            for _, _, _, after in steps] == [oh, oh, 3]


@pytest.mark.parametrize(("substrate", "products"), [
    ("O=C1OCCC1", ["OCCCC(=O)[O-]", "[Na+]"]),
    ("COC(=O)CCC(=O)OC", ["CO", "CO", "[O-]C(=O)CCC(=O)[O-]", "[Na+]", "[Na+]"]),
    ("CC(=O)OCC(OC(C)=O)COC(C)=O", ["OCC(O)CO"] + ["CC(=O)[O-]", "[Na+]"] * 3),
])
def test_complete_group_and_distinct_hydroxides(substrate, products):
    row = predict_reaction(substrate, "NaOH/H2O (excess)")["candidates"].iloc[0]
    steps = _path(Chem.MolFromSmiles(substrate), row)
    count = products.count("[Na+]")
    assert len(steps) == 3 * count
    assert Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])) == Chem.CanonSmiles(".".join(products))
    for i, (_, before, moves, after) in enumerate(steps):
        assert len(moves) == 2
        assert Chem.GetFormalCharge(after) == 0
        assert before.GetNumAtoms() == after.GetNumAtoms() == steps[0][1].GetNumAtoms()
        assert len(after.GetSubstructMatches(Chem.MolFromSmarts("[OH-]"))) == count - i // 3 - 1


def test_reject_wrong_site_and_missing_counterion():
    substrate = "CCCC(=O)OCCOC(=O)CCC"
    mol = Chem.MolFromSmiles(substrate)
    row = predict_reaction(substrate, "NaOH/H2O (excess)")["candidates"].iloc[0]
    incomplete = row.copy()
    incomplete["products"] = row.products[:-1]
    with pytest.raises(ValueError, match="product group"):
        _path(mol, incomplete)
    row.changes["broken_bonds"][0] = (5, 6)
    with pytest.raises(ValueError, match="every ester"):
        _path(mol, row)
