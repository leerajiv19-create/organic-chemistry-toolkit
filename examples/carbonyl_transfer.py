"""Trace a carbonyl donor and distinguish alternative sites from coproducts."""
import organic_chemistry_toolkit as octk


def plan(target, stock, depth):
    report = octk.plan_retrosynthesis(
        target, stock, stock_only=True, carbon_stock=True, strict_stereo=True,
        review_competition=True, max_steps=depth, max_nodes=30,
        forward_depth=1, first_match=True, show=False,
    )
    assert report["found"]
    return report["steps"]


if __name__ == "__main__":
    route = plan("CCN[13C](=O)N1CCCCC1", ["CCN", "O=[13C](Cl)Oc1ccccc1", "N1CCCCC1"], 2)
    for step in route.itertuples():
        print(step.reaction, "→", step.product, "coproducts:", step.coproducts)
    assert "[13C]" in route.iloc[-1]["product"] and "Oc1ccccc1" in route.iloc[-1]["coproducts"]

    step, = plan("Cn1ccc(=O)cc1N", ["CI", "Nc1cc(=O)cc[nH]1"], 1).itertuples()
    assert len(step.other_products) == 2 and step.selectivity == "unranked"
    print("Requested ring N product:", step.product)
    print("Other sites (separate possibilities):", step.other_products)

    result = octk.reaction_outcomes("CCOC(=O)CCC(=O)OC", "complete methyl/ethyl diester hydrolysis")
    products, = result["outcomes"]
    assert set(products) == {"CO", "CCO", "O=C(O)CCC(=O)O"}
    print("Products formed together:", products)
