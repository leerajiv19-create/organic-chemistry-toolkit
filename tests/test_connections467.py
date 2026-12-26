"""Independent transfer checks on substituted substrates and exact stock joins."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _closures467 as t
from organic_chemistry_toolkit._frontier import _halide_arms, _halide_meeting
from organic_chemistry_toolkit.route_planner import _step


@pytest.mark.parametrize("name,feeds,products", [
    (t._INDOLE, ("Nc1cc(F)ccc1I", "C#CC(C)C"), ("CC(C)c1cc2ccc(F)cc2[nH]1", "I")),
    (t._MOM, ("CO[13CH2]Oc1cccc(Cl)c1",), ("Oc1cccc(Cl)c1", "[13CH2]=O", "CO")),
    (t._CYCLO[0], ("CCOC(=O)Cc1ccccc1F", "BrCCBr"), ("CCOC(=O)C1(c2ccccc2F)CC1", "Br", "Br")),
    (t._CYCLO[1], ("COC(=O)Cc1ccccc1Cl", "BrCCCl"), ("COC(=O)C1(c2ccccc2Cl)CC1", "Br", "Cl")),
    (t._HYDANTOIN[0], ("COC(=O)C1(CCCCC1)NC(=O)Nc1ccc(F)cc1",),
     ("O=C1NC2(CCCCC2)C(=O)N1c1ccc(F)cc1", "CO")),
    (t._HYDANTOIN[1], ("CCOC(=O)CNC(=O)Nc1ccc(C)cc1",), ("O=C1NCC(=O)N1c1ccc(C)cc1", "CCO")),
])
def test_forward_and_reverse(name, feeds, products):
    report = octk.reaction_outcomes(feeds[0], name, *feeds[1:], explain=True)
    assert not report["blocked"] and not report["invalid_outcomes"]
    assert Counter(map(Chem.CanonSmiles, products)) in list(map(Counter, report["outcomes"]))
    if name != t._MOM:  # The removed isotope cannot be inferred from phenol.
        assert any(c["forward_reaction"] == name and c["forward_status"] == "exact_match"
                   and Counter(c["precursors"]) == Counter(map(Chem.CanonSmiles, feeds))
                   for c in octk.retrosynthesis(products[0], return_details=True))


@pytest.mark.parametrize("name,feeds", [
    (t._INDOLE, ("Nc1cccc(I)c1", "C#CCC")),
    (t._INDOLE, ("Nc1ccccc1I", "CC#CCC")),
    (t._CYCLO[1], ("COC(=O)Cc1ccccc1", "ClCCCl")),
    (t._CYCLO[0], ("COC(=O)Cc1ccc(O)cc1", "BrCCBr")),
    (t._HYDANTOIN[0], ("COC(=O)[C@H](C)NC(=O)Nc1ccccc1",)),
    (t._MOM, ("COCOc1ccc(NC(=O)OC(C)(C)C)cc1",)),
])
def test_reject_unsupported_closures(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]


def test_exact_arm_and_prepared_partner():
    arms = set(_halide_arms(["C[13CH2]Br", "CCF"]))
    product = "C[13CH2]OC[C@H](C)F"
    partner = {Chem.CanonSmiles("OC[C@H](C)F")}
    assert _halide_meeting(product, arms, partner)
    assert not _halide_meeting(product.replace("@", "@@"), arms, partner)
    assert not _halide_meeting(product.replace("[13CH2]", "C"), arms, partner)


def test_conjugate_risk_and_transient_endpoint():
    step = _step(("C=CC(=O)OC", "CNC"), "ester aminolysis", "C=CC(=O)N(C)C", "")
    assert "aza-Michael" in str(step["cautions"]) and step["alternatives"] >= 1
    plan = octk.plan_retrosynthesis("CCC(O)N1CCCC1", ["CCC=O", "C1CCNC1"],
                                    max_steps=1, stock_only=True, first_match=True, show=False)
    assert not plan["found"]


@pytest.mark.parametrize("side", ["C", "CC", "Cc1ccccc1"])
def test_protect_before_activating_amino_acid(side):
    acid = f"N[C@H]({side})C(=O)O"
    boc = "CC(C)(C)OC(=O)"
    r = octk.plan_retrosynthesis(boc + acid[:-1] + "NCC", [acid, "CCN", boc + "OC(=O)OC(C)(C)C"],
        max_steps=2, stock_only=True, carbon_stock=True, first_match=True, show=False)
    assert r["steps"].reaction.tolist() == ["explicit Boc2O amine protection", "amide formation"]


def test_sulfonate_must_be_made_from_the_actual_donor():
    r = octk.plan_retrosynthesis("COCCC(C(=O)OCC)C(=O)OCC",
        ["COCCO", "CCS(=O)(=O)Cl", "CCOC(=O)CC(=O)OCC"], max_steps=2,
        forward_depth=0, first_match=True, stock_only=True, carbon_stock=True, show=False,
        exclude=["PBr3 alcohol substitution", "alcohol to bromide", "alcohol to chloride", "alcohol to iodide"])
    first, second = r["steps"].itertuples()
    assert "CCS(=O)(=O)Cl" in first.inputs
    assert first.product in second.inputs and second.reaction == "enolate alkylation"
