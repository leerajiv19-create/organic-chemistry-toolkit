"""Acid chloride capture must precede exchange at a surviving ester."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction, reaction_outcomes


@pytest.mark.parametrize("reaction,substrate,partner,blocked_input", [
    ("ester aminolysis", "CCOC(=O)C(=O)Cl", "NN", 1),
    ("ester aminolysis", "CC(=O)OC", "NCCC(=O)Cl", 2),
    ("transesterification", "COC(=O)CCC(=O)Cl", "CCO", 1),
    ("transesterification", "CC(=O)OCC", "OCCC(=O)Cl", 2),
    ("lactone alcoholysis", "O=C1OCCC1", "OCCC(=O)Cl", 2),
    ("ester ammonolysis", "CCOC(=O)C(=O)Cl", None, 1),
    ("methyl ester to ethyl ester", "COC(=O)CCC(=O)Cl", None, 1),
    ("ethyl ester to methyl ester", "CCOC(=O)CCC(=O)Cl", None, 1),
])
def test_block_exchange_with_acid_chloride(reaction, substrate, partner, blocked_input):
    report = reaction_outcomes(substrate, reaction, partner, explain=True)
    assert report["blocked"] and not report["outcomes"]
    assert report["blocked_reasons"] == [f"Input {blocked_input} contains competing acid chloride."]


@pytest.mark.parametrize("substrate,partner,template,product,extras", [
    ("CCOC(=O)C(=O)Cl", "C1COCCN1", "acid chloride aminolysis",
     "CCOC(=O)C(=O)N1CCOCC1", "C1COCC[NH2+]1.[Cl-]"),
    ("CCOC(=O)C(=O)N1CCOCC1", "NN", "ester aminolysis",
     "NNC(=O)C(=O)N1CCOCC1", "CCO"),
    ("COC(=O)CCC(=O)Cl", "CN", "acid chloride aminolysis",
     "COC(=O)CCC(=O)NC", "C[NH3+].[Cl-]"),
    ("COC(=O)CCC(=O)NC", "CCN", "ester aminolysis",
     "CCNC(=O)CCC(=O)NC", "CO"),
    ("CCOC(=O)C(=O)Cl", "CCO", "alcohol acylation with acid chloride",
     "CCOC(=O)C(=O)OCC", "CC[NH+](CC)CC.[Cl-]"),
])
def test_acyl_site_and_complete_replay(substrate, partner, template, product, extras):
    expected = [(Chem.CanonSmiles(product),)]
    inputs = (partner, substrate) if template == "alcohol acylation with acid chloride" else (substrate, partner)
    assert reaction_outcomes(inputs[0], template, inputs[1])["outcomes"] == expected
    args = substrate, "acyl chloride + nucleophile"
    report = predict_reaction(*args, second=partner)
    assert report["candidates"].products.tolist() == expected
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["skeleton"] == check["mechanism"] == "pass"
    steps = generate_mechanism(*args, second=partner, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass"] * 3
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(product + "." + extras)


@pytest.mark.parametrize("substrate,partner", [
    ("CCOC(=O)C(=O)Cl", "NCCO"),
    ("CCOC(=O)C(=O)Cl", "NCCN"),
    ("CCOC(=O)C(=O)N1CCOCC1", "CNN"),
    ("CCOC(=O)C(=O)OCC", "NN"),
])
def test_no_unresolved_site_choice(substrate, partner):
    assert predict_reaction(substrate, "acyl chloride + nucleophile", second=partner)["candidates"].empty
