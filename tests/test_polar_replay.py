import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism
from organic_chemistry_toolkit.electron_flow import _inventory


@pytest.mark.parametrize("substrate,key,partner,expected,count", [
    ("CCC(=O)O", "CH3I/K2CO3", None, "CCC(=O)OC.O=C([O-])O.[I-]", 2),
    ("Fc1ccccc1[N+](=O)[O-]", "alkylamine/SNAr", "CCN",
     "CCNc1ccccc1[N+](=O)[O-].CC[NH3+].[F-]", 3),
    ("CC(C)=C", "H2SO4/benzene", "c1ccccc1", "CC(C)(C)c1ccccc1.OS(=O)(=O)O", 3),
    ("COC(OC)CCc1ccccc1N", "H3O+ then TsOH", None, "C1=Nc2ccccc2CC1.CO.CO.O.[OH3+]", 13),
])
def test_polar_paths_balance_every_fragment(substrate, key, partner, expected, count):
    flow = generate_mechanism(substrate, key, second=partner, show=False)
    steps = flow["steps"]
    assert len(steps) == count and steps.verified.all()
    assert steps.before.tolist()[1:] == steps.after.tolist()[:-1]
    assert all(n == 2 for n in steps.electrons_per_arrow)
    start = _inventory(Chem.MolFromSmiles(steps.before.iloc[0]))
    assert all(_inventory(Chem.MolFromSmiles(s)) == start for s in steps.after)
    assert Chem.CanonSmiles(steps.after.iloc[-1]) == Chem.CanonSmiles(expected)
    if key == "H3O+ then TsOH":
        assert Chem.CanonSmiles("Nc1ccccc1CCC=O") in Chem.CanonSmiles(steps.after.iloc[6]).split(".")


def test_syn_osmate_stereochemistry_and_workup():
    for smiles, labels in [(r"C/C=C\C", [("R", "S")]), ("C/C=C/C", [("R", "R"), ("S", "S")])]:
        flow = generate_mechanism(smiles, "OsO4", show=False)
        observed = []
        for _, path in flow["steps"].groupby("path"):
            assert len(path) == 3
            ester = Chem.MolFromSmiles(path.after.iloc[0])
            assert ester.HasSubstructMatch(Chem.MolFromSmarts("[Os]1OCCO1"))
            final = Chem.MolFromSmiles(path.after.iloc[-1])
            assert _inventory(ester) == _inventory(final)
            assert final.HasSubstructMatch(Chem.MolFromSmarts("[OH]CC[OH]"))
            observed.append(tuple(sorted(tag for _, tag in Chem.FindMolChiralCenters(final))))
        assert sorted(observed) == labels
