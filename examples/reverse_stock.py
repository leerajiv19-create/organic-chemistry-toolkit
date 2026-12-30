"""Compare possible precursors with a route from the supplied bottle."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    acid = "CCC(=O)O"
    for cut in octk.retrosynthesis(acid, return_details=True):
        if cut["forward_reaction"] == "ester hydrolysis" and cut["forward_status"] == "exact_match":
            print("Possible ester:", cut["precursors"][0])

    plan = octk.plan_retrosynthesis(
        acid, ["CCC(=O)O[13CH2]CC"], final_reaction="ester hydrolysis",
        stock_only=True, carbon_stock=True, first_match=True, max_steps=1,
        forward_depth=0, show=False)
    step, = plan["steps"].itertuples()
    print("Actual ester:", step.inputs[0], "Alcohol released:", step.coproducts)
    assert "CC[13CH2]O" in step.coproducts

    route = octk.plan_retrosynthesis(
        "CCOC(=O)N(C)CCCCO", ["CN(CCCC=O)C(=O)OCc1ccccc1", "CCOC(=O)Cl"],
        stock_only=True, carbon_stock=True, first_match=True, max_steps=3,
        strict_stereo=True, review_competition=True, max_nodes=30, forward_depth=1, show=False)
    assert route["found"]
    for step in route["steps"].itertuples():
        print(step.reaction, "->", step.product, step.cautions)
