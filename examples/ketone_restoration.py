"""Which ketone can supply the five carbons of pentane?"""
import organic_chemistry_toolkit as octk


def main():
    name = "Wolff-Kishner reduction"
    cuts = octk.retrosynthesis("CCCCC", return_details=True)
    ketones = {cut["precursors"][0] for cut in cuts
               if cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"}
    assert ketones == {"CCC(=O)CC", "CCCC(C)=O"}
    print("Possible ketones:", sorted(ketones))

    # Carbon-13 stays in the chain. Oxygen-18 leaves the organic product.
    feed = "CC[13C](=[18O])CC"
    result = octk.plan_retrosynthesis(
        "CC[13CH2]CC", [feed], stock_only=True, carbon_stock=True,
        forward_depth=0, max_steps=1, final_reaction=name, first_match=True, show=False)
    step, = result["steps"].itertuples()
    assert step.inputs == (feed,) and len(step.route_origins) == 5
    print(step.inputs[0], "->", step.product, "via", step.reaction)

    reaction = "ionic deoxygenation of a diaryl or propargylic benzylic alcohol"
    report = octk.reaction_outcomes("CC#C[C@H]([18OH])c1ccccc1", reaction)
    products, = report["outcomes"]
    assert set(products) == {"CC#CCc1ccccc1", "[18OH2]"}
    print("Conditional net products:", products, "(check rearrangement and alkyne reduction)")


if __name__ == "__main__":
    main()
