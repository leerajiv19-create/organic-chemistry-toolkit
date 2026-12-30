"""Compare two coupling sites, then trace a route with two different C–Br bonds."""

import organic_chemistry_toolkit as octk


def main():
    name = "aryl bromide coupling with a primary alkylamine"
    report = octk.reaction_outcomes("Cc1ccc(Br)cc1Br", name, "CCN", explain=True)
    assert len(report["outcomes"]) == 2 and not report["major_outcomes"]
    for row in report["ranked_outcomes"]:
        print(row["label"], row["products"])

    stock = ["Cc1ccc(Br)cc1", "O=C1CCC(=O)N1Br", "CCC(=O)O", "CCN"]
    result = octk.plan_retrosynthesis(
        "CCC(=O)OCc1ccc(NCC)cc1", stock, stock_only=True, carbon_stock=True,
        max_steps=3, max_nodes=30, forward_depth=1, first_match=True,
        review_competition=True, show=False)
    brominate, ester, couple = result["steps"].itertuples()
    assert brominate.product == "BrCc1ccc(Br)cc1"
    assert ester.inputs == (stock[2], brominate.product)
    assert couple.inputs == (ester.product, stock[3]) and couple.reaction == name
    for step in (brominate, ester, couple):
        print(step.reaction, "->", step.product)


if __name__ == "__main__":
    main()
