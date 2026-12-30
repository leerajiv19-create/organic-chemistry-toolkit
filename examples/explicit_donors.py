"""Follow a carbon from a formyl donor through an alcohol to a bromide."""
from collections import Counter

import organic_chemistry_toolkit as octk


stock = ["COc1ccc(Br)cc1", "CN(C)[13CH]=O", "BrC(Br)(Br)Br"]
route = octk.plan_retrosynthesis(
    "COc1ccc([13CH2]Br)cc1", stock, stock_only=True, carbon_stock=True,
    strict_stereo=True, max_steps=3, max_nodes=30, forward_depth=1,
    review_competition=True, first_match=True, show=False,
)
assert route["found"]
for step in route["steps"].itertuples():
    print(step.reaction, "→", step.product, "alongside", step.coproducts)
sources = Counter(origin[1] for origin in step.route_origins.values())
assert sources == {stock[0]: 7, stock[1]: 1}
print("Target carbons by source:", sources)

rule = "pyrazole formation from a 1,3-diketone and a monosubstituted hydrazine"
result = octk.reaction_outcomes("CC(=O)CC(=O)CC", rule, "NNc1ccccc1")
assert len(result["outcomes"]) == 2 and not result["major_outcomes"]
print("Compare the two ring orientations:", result["outcomes"])
