"""Follow an alcohol oxygen and compare two ways to close a ring."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    fluorination = octk.reaction_outcomes(
        "CCC[18OH]", "primary alcohol fluorination with DAST", "CCN(CC)S(F)(F)F")
    assert fluorination["outcomes"] == [("CCCF", "CCN(CC)S(=[18O])F", "F")]
    print("Alcohol oxygen ends up on sulfur:", fluorination["outcomes"])

    donor = "COC(C)(C)OC"
    for feed, name in (("OCCO", "vicinal diol"), ("OCCCO", "1,3-diol")):
        result = octk.reaction_outcomes(
            feed, name + " protection with 2,2-dimethoxypropane", donor)
        products, = result["outcomes"]
        assert products.count("CO") == 2
        print(name, "gives a cyclic ketal and two methanols:", products)

    # The starting ester and the ring list the neighbours in different
    # orders. The configuration at the original amino carbon is retained.
    route = octk.plan_retrosynthesis(
        "CC(C)(C)OC(=O)N1[C@@H](CC)COC1(C)C",
        ["CCOC(=O)[C@H](CC)NC(=O)OC(C)(C)C", donor],
        exclude=["ester reduction", "LiAlH4 ester reduction"],
        max_steps=2, max_nodes=30, forward_depth=0, stock_only=True,
        carbon_stock=True, first_match=True, strict_stereo=True, show=False)
    first, last = route["steps"].itertuples()
    assert first.product in last.inputs and last.coproducts == ("CO", "CO")
    for step in (first, last):
        print(step.reaction, "→", step.product, "plus", step.coproducts)
