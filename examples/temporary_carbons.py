"""Follow a labeled benzyl carbon through two different routes."""
import organic_chemistry_toolkit as octk


def main():
    report = octk.reaction_outcomes(
        "Fc1ccc([13CH2]N2CCCCC2)cc1",
        "N-debenzylative carbamoylation of a cyclic amine with a chloroformate",
        "O=C(Cl)OCc1ccccc1",
    )
    products, = report["outcomes"]
    assert len(products) == 2
    for product in products:
        print("Leaving benzyl chloride:" if "[13CH2]" in product else "Carbamate:", product)

    stock = ["OCCC(=O)O", "CCC(=O)Cl", "Br[13CH2]c1ccccc1"]
    route = octk.plan_retrosynthesis(
        "CCC(=O)OCCC(=O)O", stock, stock_only=True, carbon_stock=True,
        strict_stereo=True, max_steps=3, forward_depth=1, max_nodes=30,
        review_competition=True, first_match=True, show=False,
        final_reaction="benzyl ester deprotection",
    )
    assert route["found"]
    steps = list(route["steps"].itertuples())
    assert ["[13CH2]" in step.forward_product for step in steps] == [True, True, False]
    for step in steps:
        print(step.reaction, ":", step.forward_product)
    sources = {ref[1] for ref in steps[-1].route_origins.values()}
    assert sources == {"O=C(O)CCO", "CCC(=O)Cl"}
    print("Final carbon sources:", sorted(sources))


if __name__ == "__main__":
    main()
