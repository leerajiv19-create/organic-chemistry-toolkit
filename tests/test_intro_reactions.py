import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit


@pytest.mark.parametrize("substrate,reagent,product", [
    ("C[C@H](Br)CCC", "NaSMe", "C[C@@H](SC)CCC"),
    ("CC[C@H](I)CCC", "PhSNa", "CC[C@@H](Sc1ccccc1)CCC"),
    ("CC(C)C(Cl)CCC", "water", "CC(C)(O)CCCC"),
    ("CC(C)C(Br)CCC", "ethanol", "CC(C)(OCC)CCCC"),
    ("C=CC=C", "HCl", "CC=CCCl"),
    ("C=CC=C", "HBr", "CC=CCBr"),
    ("CCC(C)(C)C=C", "H3O+", "CCC(C)(O)C(C)C"),
    ("OCCCCC=C", "Br2", "BrC[C@H]1CCCCO1"),
    ("OCCCCC=C", "Br2", "BrC[C@@H]1CCCCO1"),
    ("CC(C)=CCCC1OC1(C)C", "H3O+", "CC(C)=C1CCC(O)C1(C)C"),
])
def test_intro_arrow_replay(substrate, reagent, product):
    report = kit.generate_mechanism(substrate, reagent, show=False)
    finals = set()
    for _, path in report["steps"].groupby("path"):
        assert path.after.tolist()[:-1] == path.before.tolist()[1:]
        for step in path.itertuples():
            assert kit.check_balance([step.before], [step.after])["balanced"]
        finals.update(Chem.MolToSmiles(Chem.MolFromSmiles(path.after.iloc[-1])).split("."))
    assert Chem.CanonSmiles(product) in finals


@pytest.mark.parametrize("substrate,reagent", [
    ("CC(C)(C)Cl", "NaSPh"), ("CC(C)(C)CBr", "NaSMe"), ("CCOC(Cl)C", "NaSMe"),
    ("CCCl", "MeOH"), ("CC(C)(C)O", "NaOCl/AcOH"), ("CC(Br)CC", "H2O"),
])
def test_unsupported_paths(substrate, reagent):
    assert kit.predict_reaction(substrate, reagent)["status"] == "no prediction"


def test_solvolysis_competition():
    result = kit.generate_mechanism("CC(C)(C)Br", "EtOH", show=False)
    assert set(result["steps"].mechanism) == {"SN1", "E1"}
    assert result["status"] == "unranked"
    assert kit.predict_reaction("C=CCC=C", "HBr")["candidates"].template.eq("alkene hydrohalogenation").all()


def test_equilibrium_is_an_explicit_assumption():
    assert kit.predict_reaction("C=CC=C", "HBr")["favored"] is None
    assert kit.predict_reaction("C=CC=C", "HBr (thermodynamic)")["favored"] == ("CC=CCBr",)
    assert kit.predict_reaction("C1=CC=CCC1", "HCl (thermodynamic)")["favored"] is None
    assert kit.predict_reaction("C=CCC=C", "HBr (thermodynamic)")["status"] == "no prediction"


def test_inductive_distance_and_weak_acids():
    acids = ["BrCC(=O)O", "BrCCC(=O)O", "BrCCCC(=O)O", "CCCCC(=O)O"]
    assert kit.compare_acidity(acids[::-1]).compound.drop_duplicates().tolist() == acids
    assert kit.compare_acidity(["CCC", "CC=C", "CC#C"]).compound.drop_duplicates().tolist() == ["CC#C", "CC=C", "CCC"]
    assert len(kit.protonation_states("CC=C")) == 1
