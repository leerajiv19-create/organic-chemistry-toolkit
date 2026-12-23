"""Check condition and structure changes independently of the course examples."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._independent_review import _verify


@pytest.mark.parametrize("start,expected", [
    ("C[C@H](O)CCC", "C[C@@H](Br)CCC"),
    ("CCC[C@H](O)C", "CCC[C@@H](Br)C"),
    ("C[C@H](O)CC[C@H](C)CC", "C[C@@H](Br)CC[C@H](C)CC"),
    ("CC(O)CCC", "CC(Br)CCC"),
    ("OC1CCCC1", "BrC1CCCC1"),
    ("CCC[18OH]", "CCCBr"),
])
def test_activation_and_backside_attack(start, expected):
    product = Chem.CanonSmiles(expected)
    report = octk.predict_reaction(start, "PBr3", "ether")
    assert report["candidates"].products.tolist() == [(product,)]
    # Isotope-labelled substrates are outside the endpoint preference model.
    assert report["favored"] == (None if "18O" in start else (product,))
    review, = report["audit"]["independent"]
    assert review["net_balance"] == review["mechanism"] == "pass"
    steps = octk.generate_mechanism(start, "PBr3", "ether", show=False, enumerate_faces=True)["steps"]
    assert steps.independent_electrons.tolist() == ["pass", "pass"]
    assert steps.after[0] == steps.before[1] and "[Br-]" in steps.after[0]
    coproduct = "[18OH]P(Br)Br" if "18O" in start else "OP(Br)Br"
    assert set(steps.after[1].split(".")) == {product, coproduct}


def test_reject_retention_wrong_site_and_spurious_charge():
    start = "C[C@H](O)CCC"
    for wrong, field in [("C[C@H](Br)CCC", "stereo"), ("BrCCCCC", "mechanism"), ("CC[CH+]CC", "charge")]:
        report = octk.predict_reaction(start, "PBr3")
        report["candidates"].at[0, "products"] = (wrong,)
        review, = _verify(report, [Chem.MolFromSmiles(start)])
        assert review[field] == "fail"


@pytest.mark.parametrize("solvent", ["water", "EtOH", "THF/H2O"])
def test_protic_medium_intercepts_activation(solvent):
    assert octk.predict_reaction("CCCO", "PBr3", solvent)["candidates"].empty


@pytest.mark.parametrize("start", ["CC(C)(C)CO", "OC1CCC1", "C=CCO", "OCCCO"])
def test_no_simple_substitution_preference(start):
    assert not octk.predict_reaction(start, "PBr3")["favored_groups"]


def test_mild_excess_borohydride_selects_site_not_face():
    args = ("CC(=O)CCC(=O)OC", "NaBH4 (excess)", "EtOH")
    report = octk.predict_reaction(*args, enumerate_faces=True)
    assert report["favored"] is None
    assert set(report["favored_groups"]) == {
        (Chem.CanonSmiles(f"C[C{tag}H](O)CCC(=O)OC"),) for tag in ("@", "@@")}
    assert not octk.predict_reaction(*args, temperature=80)["favored_groups"]


def test_ester_double_addition_and_real_competition():
    def predict(start):
        return octk.predict_reaction(start, "Grignard", "THF", second="CC[Mg]Br")

    simple = predict("CC(C)C(=O)OCC")
    assert simple["favored"] == (Chem.CanonSmiles("CC(C)C(O)(CC)CC"),)
    warning = "Input 1 contains competing carbonyl."
    assert warning not in simple["notes"]
    competing = predict("N#CCCC(=O)OC")
    assert warning in competing["notes"] and not competing["favored_groups"]
    assert not predict("CC(C)(C)C(=O)OC")["favored_groups"]
