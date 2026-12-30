"""Trace a temporary acetate and compare two depictions of a triazole."""
from collections import Counter

import organic_chemistry_toolkit as octk


def route(goal, stock, depth):
    result = octk.plan_retrosynthesis(
        goal, stock, stock_only=True, carbon_stock=True, strict_stereo=True,
        max_steps=depth, max_nodes=30, forward_depth=1, first_match=True,
        review_competition=True, show=False,
    )
    assert result["found"]
    steps = result["steps"]
    for step in steps.itertuples():
        print(step.reaction, "→", step.product)
        print("Coproducts:", step.coproducts, "Alternatives:", step.other_products)
        print(step.conditions, *step.cautions)
    print("Target carbons by feed:", Counter(v[1] for v in steps.iloc[-1].route_origins.values()))
    return steps


if __name__ == "__main__":
    steps = route("CCOC(=O)c1ccc(COC)nc1",
                  ["CCOC(=O)c1ccc(C)nc1", "OOC(=O)c1cccc(Cl)c1", "CC(=O)OC(C)=O", "CI"], 4)
    assert steps.reaction.iloc[2] == "ethanolic acetate deprotection"
    assert steps.iloc[2].coproducts == ("CCOC(C)=O",)

    steps = route("CCn1c(C)nnc1S", ["CC(=O)NN", "CCN=C=S"], 2)
    assert ("CCn1c(C)n[nH]c1=S", "O") in steps.iloc[-1].other_products

    products = octk.reaction_outcomes("CCCOS(C)(=O)=O", "mesylate displacement with a thiol", "C[34SH]")
    print("Sulfur label in the thioether:", products["outcomes"])
    assert any("CCC[34S]C" in group for group in products["outcomes"])
