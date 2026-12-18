"""Check actual endpoints, not just electron conservation."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify


def _check(start, key, medium=""):
    report = kit.predict_reaction(start, key, medium)
    assert not report["favored_groups"] and not report["excluded"]
    steps = kit.generate_mechanism(start, key, solvent=medium, show=False)["steps"]
    assert steps.independent_electrons.eq("pass").all()
    for number, row in enumerate(report["candidates"].itertuples(), 1):
        if "allylic_path" not in row.changes:
            continue
        audit = report["audit"]["independent"][number-1]
        assert audit["status"] != "fail" and audit["mechanism"] == "pass"
        path = steps[steps.path == number]
        assert path.before.tolist()[1:] == path.after.tolist()[:-1]
        fragments = Chem.GetMolFrags(Chem.MolFromSmiles(path.iloc[-1].after), asMols=True)
        assert row.products[0] in {Chem.MolToSmiles(m) for m in fragments}
    return report


@pytest.mark.parametrize("halide", ["Br", "I"])
def test_inversion_remote_attack_and_local_competition(halide):
    start = f"C[C@H]({halide})/C=C/CC(C)=O"
    report = _check(start, "NaNH2")
    rows = report["candidates"]
    assert rows.mechanism.value_counts().to_dict() == {"SN2": 1, "SN2′": 2, "1,4 elimination": 4, "E2": 1}
    assert rows.iloc[0].products == (Chem.CanonSmiles("C[C@@H](N)/C=C/CC(C)=O"),)
    assert len(set(rows.products)) == 8
    assert (Chem.CanonSmiles("C=C/C=C/CC(C)=O"),) in set(rows.products)
    rows.at[0, "products"] = (Chem.CanonSmiles("C[C@H](N)/C=C/CC(C)=O"),)
    assert _verify(report, [Chem.MolFromSmiles(start)])[0]["stereo"] == "fail"


def test_competing_allylic_shifts_and_bromide_capture():
    start = "CC(C)(C)/C=C/C(O)C(C)C"
    r = _check(start, "HBr", "AcOH")
    rows = r["candidates"]
    dienes = rows[rows.template.str.startswith("allylic dehydration")]
    assert len({Chem.CanonSmiles(x, useChiral=0) for x, in dienes.products}) == 4
    assert len(dienes) == 6 and len(rows) > len(dienes)
    assert "E1 with hydride shift" in set(dienes.mechanism)
    assert not kit.predict_reaction(start, "HBr")["candidates"].template.str.startswith("allylic dehydration").any()
    changed = dienes[dienes.template.str.endswith("methyl shift")].index[0]
    rows.at[changed, "products"] = dienes.iloc[0].products
    assert _verify(r, [Chem.MolFromSmiles(start)])[changed]["skeleton"] == "fail"


def test_silver_assisted_loss_separate_from_thermal_comparisons():
    r = _check("C=CCC(Br)C=C", "AgNO3")
    assert set(r["candidates"].products) == {("C=C/C=C/C=C",), ("C=C/C=C\\C=C",)}
    cope, closure = r["thermal_comparisons"]
    assert cope["template"] == "Cope rearrangement" and cope["products"] == [("C=CCCC=CBr",)]
    assert closure["template"] == "thermal 6pi closure" and closure["substrate"] == "C=C/C=C\\C=C"
    assert closure["products"] == [(Chem.CanonSmiles("C1=CC=CCC1"),)]
    assert not _check("CC(I)C=C", "AgNO3")["thermal_comparisons"]


@pytest.mark.parametrize("mode", ["thermal", "photochemical"])
@pytest.mark.parametrize("arm", ["C", "C(Br)"])
def test_triene_checks_chain_sides_not_cip(mode, arm):
    template = mode + " 6pi closure"
    assert not kit.reaction_outcomes(f"C=C/{arm}=C/C=C", template)["outcomes"]
    assert kit.reaction_outcomes(f"C=C/{arm}=C\\C=C", template)["outcomes"]


@pytest.mark.parametrize("start", ["CCBr", "C=CBr", "C=CC(O)CC", "C1=CC(Br)CCC1", "CC(Cl)C=C"])
def test_silver_scope(start):
    assert kit.predict_reaction(start, "AgNO3")["candidates"].empty


def test_acetonide_requires_correct_partner_and_ring_faces():
    template = "1,4-diol acetonide formation"
    cis = "O=C1C[C@H](CO)[C@H](CO)C1"
    product = Chem.CanonSmiles("O=C1C[C@H]2COC(C)(C)OC[C@H]2C1")
    assert kit.reaction_outcomes(cis, template, "CC(C)=O")["outcomes"] == [(product,)]
    for other in ["O=C1C[C@H](CO)[C@@H](CO)C1", "O=C1CC(CO)C(CO)C1"]:
        assert not kit.reaction_outcomes(other, template, "CC(C)=O")["outcomes"]
    assert not kit.reaction_outcomes(cis, template, "CCC(C)=O")["outcomes"]


@pytest.mark.parametrize("start,target,medium", [
    ("O=CC1(CC(C)=O)CCC(OCc2ccccc2)CC1", "O=C1C=CC2(CCC(OCc3ccccc3)CC2)C1", ""),
    ("CC(=O)C(CC(=O)OCC)(C(=O)OCC)CCC(C)=O", "CC1=CC(=O)CCC1(CC(=O)OCC)C(=O)OCC", "EtOH"),
])
def test_annulation_forward_and_exact_stock(start, target, medium):
    template = "intramolecular aldol condensation"
    r = kit.generate_mechanism(start, template, solvent=medium, show=False)
    assert (Chem.CanonSmiles(target),) in set(r["candidates"].products)
    assert len(r["steps"]) == len(r["candidates"]) * 5 and r["steps"].independent_electrons.eq("pass").all()
    plan = kit.plan_retrosynthesis(target, [start], stock_only=True, carbon_stock=True,
                                   max_steps=1, forward_depth=0, show=False)
    assert plan["found"] and template in set(plan["steps"].reaction)


def test_mixed_ester_alkoxides_not_assumed():
    start = "CC(=O)C(CC(=O)OC)(C(=O)OCC)CCC(C)=O"
    assert kit.predict_reaction(start, "intramolecular aldol")["candidates"].empty
