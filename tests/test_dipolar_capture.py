import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._dipolar_capture import _endpoint


@pytest.mark.parametrize("source,partner", [("CC#[N+][O-]", "C#CC(=O)OC"),
                                           ("[O-][N+]#CC", "COC(=O)C#C")])
def test_isoxazole_orientations(source, partner):
    result = predict_reaction(source, "heat", second=partner)
    assert set(result["candidates"].products) == {("COC(=O)c1conc1C",), ("COC(=O)c1cc(C)no1",)}
    assert not result["favored_groups"]
    assert all(a["net_balance"] == a["mechanism"] == "pass" for a in result["audit"]["independent"])
    steps = generate_mechanism(source, "heat", second=partner, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass", "pass"]
    row = result["candidates"].iloc[0]
    row.sites[4] = row.sites[5]
    assert _endpoint(Chem.MolFromSmiles(source), Chem.MolFromSmiles(partner), row)[0] is None


def test_symmetry_and_isotope_breaking():
    for partner, count in [("CC#CC", 1), ("[13CH3]C#CC", 2), ("C#CC#C", 0), ("C=CC#C", 0)]:
        result = predict_reaction("CC#[N+][O-]", "nitrile oxide [3+2]", second=partner)
        assert len(result["candidates"]) == count
        assert not result["favored_groups"]
