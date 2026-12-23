import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._independent_review import _verify

KEY = "2 Na2CO3 then EtBr then H3O+"
START = "O=C(O)c1ccc(O)cc1"
ETHER = "CCOc1ccc(C(=O)O)cc1"
ESTER = "CCOC(=O)c1ccc(O)cc1"


@pytest.mark.parametrize("start,ether,ester", [
    (START, ETHER, ESTER),
    ("Oc1cccc(C(=O)O)c1", "CCOc1cccc(C(=O)O)c1", "CCOC(=O)c1cccc(O)c1"),
])
def test_two_carbonates_then_one_ethylation(start, ether, ester):
    for drawing in Chem.MolToRandomSmilesVect(Chem.MolFromSmiles(start), 4, randomSeed=80):
        report = kit.predict_reaction(drawing, KEY, product_formula="C9H10O3")
        assert report["favored_groups"] == [(ether,)]
        assert report["minor_groups"] == [(ester,)]
        assert all(a["mechanism"] == a["net_balance"] == a["charge"] == "pass"
                   for a in report["audit"]["independent"])
    steps = kit.generate_mechanism(start, KEY, show=False)["steps"]
    assert len(steps) == 8 and steps.independent_electrons.eq("pass").all()
    assert steps.charge.eq(-3).all()
    for i, product in enumerate((ether, ester), 1):
        first, second, substitution, workup = steps[steps.path == i].after
        assert Chem.MolFromSmiles(first).HasSubstructMatch(Chem.MolFromSmarts("[OH]c"))
        assert Chem.MolFromSmiles(second).HasSubstructMatch(Chem.MolFromSmarts("[O-]c"))
        assert "[Br-]" in substitution and "[O+]" in substitution
        assert Chem.CanonSmiles(workup) == Chem.CanonSmiles(product + ".[Br-].O.O=C(O)[O-].O=C(O)[O-]")


def test_site_swap_and_unjustified_preferences():
    report = kit.predict_reaction(START, KEY)
    report["candidates"].at[0, "products"] = (ESTER,)
    audit = _verify(report, [Chem.MolFromSmiles(START)])[0]
    assert audit["net_balance"] == "pass" and audit["mechanism"] == "fail"
    for r in (kit.predict_reaction("Oc1ccccc1C(=O)O", KEY),
              kit.predict_reaction(START, KEY, solvent="DMF"),
              kit.predict_reaction(START, KEY, temperature=65)):
        assert len(r["candidates"]) == 2 and not r["favored_groups"] and not r["minor_groups"]
    assert not kit.reaction_outcomes(START, "Williamson ether synthesis", "CCBr")["outcomes"]


@pytest.mark.parametrize("start", ["Oc1ccccc1", "O=C(O)c1ccccc1", "Oc1cc(O)ccc1C(=O)O",
                                   "O=C([O-])c1ccc(O)cc1", "Oc1ccccc1.CC(=O)O"])
def test_incompatible_inventory(start):
    assert kit.predict_reaction(start, KEY)["candidates"].empty
