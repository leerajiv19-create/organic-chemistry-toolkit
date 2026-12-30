"""Compare candidate sites and keep nitrogen protected through O-alkylation."""
import organic_chemistry_toolkit as octk


def first_plan(target, feeds, steps):
    report = octk.plan_retrosynthesis(
        target, feeds, max_steps=steps, max_nodes=30, forward_depth=1,
        stock_only=True, carbon_stock=True, strict_stereo=True,
        review_competition=True, first_match=True, show=False,
    )
    assert report["found"]
    return report["steps"]


if __name__ == "__main__":
    print(octk.reaction_outcomes("Cc1ccn(C2CCCCO2)n1", "azole N-THP deprotection")["outcomes"])
    for target, stock in [
        ("CS(=O)(=O)Nc1ccc(Nc2ccccc2)cc1", ["CS(=O)(=O)Cl", "Nc1ccc(Nc2ccccc2)cc1"]),
        ("Cn1nc(-c2ccc(O)cc2)oc1=O", ["CI", "O=c1[nH]nc(-c2ccc(O)cc2)o1"]),
    ]:
        step, = first_plan(target, stock, 1).itertuples()
        assert step.other_products and step.selectivity == "unranked"
        print(step.reaction, "\nChosen target:", target, "\nAlternatives:", step.other_products)

    route = first_plan("CCOc1ccc(C2CCNCC2)cc1",
                       ["CC(=O)Oc1ccc(C2CCN(C)CC2)cc1", "O=C(Cl)Oc1ccccc1", "CCI"], 4)
    for step in route.itertuples():
        print(step.reaction, "→", step.product)
