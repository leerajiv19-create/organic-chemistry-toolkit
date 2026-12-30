"""Compare two nitrogen sites and trace a discarded carboxyl group."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    substrate = "NCCc1ccc(N)cc1"
    donor = "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"
    name = "mono-Boc transfer to an alkylamine with an aniline or phenol"
    result = octk.reaction_outcomes(substrate, name, donor)
    assert len(result["outcomes"]) == 2 and not result["major_outcomes"]
    for group in result["outcomes"]:
        print("One possible site:", group)

    # Ask specifically for acylation last. An unconstrained search can
    # also suggest acylating a diamine before installing the Boc group.
    route = octk.plan_retrosynthesis(
        "CC(C)(C)OC(=O)NCCc1ccc(NC(=O)CC)cc1", [substrate, donor, "CCC(=O)Cl"],
        final_reaction="acid chloride aminolysis",
        first_match=True, stock_only=True, carbon_stock=True, review_competition=True,
        strict_stereo=True, max_nodes=30, max_steps=2, forward_depth=1, show=False)
    first, second = route["steps"].itertuples()
    assert first.reaction == name and first.product in second.inputs
    print("Isolate:", first.product)
    print("Competing site:", first.other_products)
    print("Acylate the remaining amine:", second.product)

    result = octk.reaction_outcomes(
        "CC([13C](=O)O)C(=O)O", "malonic acid derivative decarboxylation")
    assert len(result["outcomes"]) == 2
    for group in result["outcomes"]:
        print("Possible destination of carbon-13:", group)
