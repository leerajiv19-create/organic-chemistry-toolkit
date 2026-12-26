"""Direct endpoint, atom order, isotope, workup and unsupported replay controls."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify


def chemical_key(s):
    mol = Chem.MolFromSmiles(s)
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


@pytest.mark.parametrize("key,medium,group", [
    ("NaOEt", "EtOH", "OCC"), ("HBr", "", "Br"), ("HCl", "water", "Cl"), ("H3O+", "", "O"),
])
@pytest.mark.parametrize("tag,opposite", [("@", "@@"), ("@@", "@")])
def test_anti_opening_invariant_under_input_order(key, medium, group, tag, opposite):
    mol = Chem.MolFromSmiles(f"C[C@H](CC)C[C{tag}H]1C[18O]1")
    prefix = "C[C@H](CC)C"
    expected = set()
    for donor in ([group, "O"] if medium == "water" else [group]):
        expected.add(chemical_key(f"{prefix}[C{tag}H]([18OH])C{donor}"))
        if donor != "OCC":
            expected.add(chemical_key(f"{prefix}[C{opposite}H]({donor})C[18OH]"))
    for root in (0, mol.GetNumAtoms() - 1):
        if root:
            for i, atom in enumerate(mol.GetAtoms(), 20):
                atom.SetAtomMapNum(i)
        source = Chem.MolToSmiles(mol, rootedAtAtom=root, canonical=False)
        prediction = octk.predict_reaction(source, key, solvent=medium)
        flow = octk.generate_mechanism(source, key, solvent=medium, show=False)
        assert prediction["candidates"].products.tolist() == flow["candidates"].products.tolist()
        assert {chemical_key(p) for p, in flow["candidates"].products} == expected
        assert not prediction["favored_groups"] and not prediction["minor_groups"]
        for evidence in prediction["audit"]["independent"]:
            assert all(evidence[k] == "pass" for k in
                       ("net_balance", "isotope_positions", "mechanism", "stereo", "charge"))
        assert flow["status"] == "unranked"
        for number, steps in flow["steps"].groupby("path"):
            row = flow["candidates"].iloc[number - 1]
            assert len(steps) == (3 if row.changes["incoming"] == "O" else 2)
            assert steps.verified.all() and set(steps.independent_electrons) == {"pass"}
            assert steps.mapped_before.tolist()[1:] == steps.mapped_after.tolist()[:-1]
            for step in steps.itertuples():
                assert octk.check_balance([step.before], [step.after], isotope_aware=True)["balanced"]
            assert chemical_key(row.products[0]) in map(chemical_key, steps.iloc[-1].after.split("."))


@pytest.mark.parametrize("key,solvent,expected,n", [
    ("NaOEt", "EtOH", {"CCOCC(C)O"}, 2),
    ("HCl", "", {"CC(O)CCl", "CC(Cl)CO"}, 4),
    ("HBr", "", {"CC(O)CBr", "CC(Br)CO"}, 4),
    ("H3O+", "", {"CC(O)CO"}, 3),
])
def test_audit_examples(key, solvent, expected, n):
    result = octk.generate_mechanism("CC1CO1", key, solvent=solvent, show=False)
    assert {p for p, in result["candidates"].products} == set(map(Chem.CanonSmiles, expected))
    assert len(result["steps"]) == n


def test_halide_competition_survives_formula_filter_without_false_preference():
    row = octk.predict_reaction("CC1CO1", "HBr", solvent="water", product_formula="C3H8O2")
    assert row["candidates"].products.tolist() == [("CC(O)CO",)]
    assert len(row["excluded"]) == 2 and not row["favored_groups"]


def test_wrong_label_position_and_wrong_attack_rejected():
    source = Chem.MolFromSmiles("CC1C[18O]1")
    report = octk.predict_reaction(source, "H3O+")
    rows = report["candidates"]
    assert len(rows) == 2
    rows.at[0, "products"] = rows.at[1, "products"]
    assert _verify(report, [source])[0]["isotope_positions"] == "fail"
    report = octk.predict_reaction(source, "NaOEt", solvent="EtOH")
    changes = report["candidates"].iloc[0].changes
    a, b, o = changes["terminal_opening"]
    changes["terminal_opening"] = b, a, o
    assert _verify(report, [source])[0]["status"] == "fail"


@pytest.mark.parametrize("key,solvent", [("NaOEt", "water"), ("NaOEt", "MeOH"), ("HCl", "ethanol")])
def test_mismatched_medium(key, solvent):
    assert octk.predict_reaction("CC1CO1", key, solvent=solvent)["candidates"].empty


@pytest.mark.parametrize("source,key", [("CCO", "PCC"), ("C/C=C/C", "mCPBA"), ("C/C=C\\C", "mCPBA")])
def test_prediction_only_reagent_retains_candidates(source, key):
    prediction = octk.predict_reaction(source, key)
    flow = octk.generate_mechanism(source, key, show=False)
    assert not flow["candidates"].empty and flow["candidates"].equals(prediction["candidates"])
    assert flow["steps"].empty and flow["status"] == "no mechanism"
    assert "arrow replay is not supported" in flow["notes"][-1]
    with pytest.raises(ValueError, match="path number"):
        octk.generate_mechanism(source, key, path_number=0, show=False)


def test_unknown_reagent_still_rejected():
    with pytest.raises(ValueError):
        octk.generate_mechanism("CCO", "unknown-reagent-442", show=False)
