"""Compare enolization sites and trace an actual alkyl iodide through a route."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    report = octk.reaction_outcomes(
        "CCC(C)=O", "dialkyl ketone alpha bromination with bromine", "BrBr")
    assert len(report["outcomes"]) == 2 and not report["major_outcomes"]
    for group in report["outcomes"]:
        print("Possible product with formal HBr:", group)

    amination = octk.reaction_outcomes(
        "Ic1cnccn1", "iodoazine substitution with a free amine", "CNC")
    assert amination["outcomes"] == [("CN(C)c1cnccn1", "I")]
    print("Activated ring substitution with formal HI:", amination["outcomes"])

    stock = ["Sc1ccc(O)cc1", "CC(=O)CBr", "CCCI"]
    route = octk.plan_retrosynthesis(
        "Cc1csc2ccc(OCCC)cc12", stock, max_steps=3, max_nodes=30, forward_depth=1,
        stock_only=True, carbon_stock=True, strict_stereo=True,
        first_match=True, review_competition=True, show=False)
    assert route["found"]
    for step in route["steps"].itertuples():
        print(step.reaction, step.inputs, "→", step.product)
    assert any("CCCI" in inputs for inputs in route["steps"].inputs)
