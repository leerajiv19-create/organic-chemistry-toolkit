import pytest
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _heterohalogen515 as halo


@pytest.mark.parametrize("name,sub", [
    ("LiAlH4 amide reduction", "CN(C)C(=O)C"),
    ("LiAlH4 ester reduction", "COC(=O)C"),
    ("LiAlH4 nitrile reduction", "N#CC"),
    ("LiAlH4 aldehyde reduction", "O=CC"),
    ("LiAlH4 ketone reduction", "CC(=O)C"),
    ("LiAlH4 diacid reduction", "O=C(O)C(CC(=O)O)C"),
    ("LiAlH4 acid chloride reduction", "O=C(Cl)C"),
    ("carboxylic acid reduction", "O=C(O)C"),
    ("epoxide reduction", "C1OC1C"),
])
@pytest.mark.parametrize("ring", ["n1ccccc1=O", "n1ncccc1=O"])
def test_no_selective_hydride_claim(name, sub, ring):
    report = octk.reaction_outcomes(sub + ring, name, explain=True)
    assert report["blocked"] and not report["outcomes"]
    assert "aromatic lactam" in str(report["blocked_reasons"])
    assert octk.reaction_outcomes(sub + "c1ccccc1", name)["outcomes"]


@pytest.mark.parametrize("name,x,i", [("aromatic bromination", "Br", 1),
                                      ("aromatic chlorination", "Cl", 0)])
def test_distinguish_lewis_acid_from_explicit_donor(name, x, i):
    report = octk.reaction_outcomes("Cc1ccco1", name, explain=True)
    assert report["blocked"] and not report["outcomes"]
    assert "furan" in str(report["blocked_reasons"])
    assert octk.reaction_outcomes("Cc1ccccc1", name)["outcomes"]
    mild = octk.reaction_outcomes("Cc1ccco1", halo._STEPS[i], "O=C1CCC(=O)N1" + x)
    assert len(mild["outcomes"]) == 3 and not mild["major_outcomes"]


def test_reduction_precedes_lactam_installation():
    stock = ["CN(C)C(=O)Cc1ccc(Br)cc1", "O=c1cccn[nH]1"]
    goal = "CN(C)CCc1ccc(-n2ncccc2=O)cc1"
    plan = octk.plan_retrosynthesis(goal, stock, max_steps=2, max_nodes=30,
        forward_depth=1, stock_only=True, first_match=True, carbon_stock=True, show=False)
    assert plan["found"]
    assert plan["steps"].iloc[0].reaction == "LiAlH4 amide reduction"
    assert plan["steps"].iloc[1].other_products
