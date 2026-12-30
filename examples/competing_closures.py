"""Compare ring closure through either nitrogen and inspect the final atom map."""
from collections import Counter

import organic_chemistry_toolkit as octk


def plan(target, stock, steps):
    result = octk.plan_retrosynthesis(
        target, stock, max_steps=steps, max_nodes=30, forward_depth=1,
        first_match=True, stock_only=True, carbon_stock=True,
        strict_stereo=True, review_competition=True, show=False,
    )
    assert result["found"]
    for step in result["steps"].itertuples():
        print(step.reaction, "→", step.product)
        print("Formed alongside:", step.coproducts)
        print("Alternative outcomes:", step.other_products)
    return result["steps"].iloc[-1]


if __name__ == "__main__":
    last = plan("Cc1csc(Nc2ccccc2)n1", ["CC(=O)CBr", "NC(=S)Nc1ccccc1"], 1)
    assert last.selectivity == "unranked" and len(last.other_products) == 1

    donor = "Br[13C]#[15N]"
    last = plan("[15NH2][13C]1=N[C@H](CC)CO1",
                ["CC(C)(C)OC(=O)N1[C@H](CC)COC1(C)C", donor], 2)
    counts = Counter(origin[1] for origin in last.route_origins.values())
    print("Target carbons by source:", counts)
    assert sorted(counts.values()) == [1, 4]
