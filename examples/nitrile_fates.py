"""Follow labelled nitrogen through two reactions, then compare competing sites."""
import organic_chemistry_toolkit as octk


nitrile = "CC[13C]#[15N]"
closure = "nitrile condensation with ethylenediamine to an imidazoline"
ring = octk.reaction_outcomes(nitrile, closure, "NCCN")
assert ring["outcomes"] == [("CC[13C]1=NCCN1", "[15NH3]")]
print("Ring and ammonia:", ring["outcomes"])

amine = octk.reaction_outcomes(nitrile, "borane nitrile reduction")
assert amine["outcomes"] == [("CC[13CH2][15NH2]",)]
print("Reduction retains nitrogen:", amine["outcomes"])

# Two nitrogens and two possible leaving groups: inspect the other products.
route = octk.plan_retrosynthesis(
    "CNCCCNc1nccc(F)n1", ["Clc1nccc(F)n1", "CNCCCN"],
    stock_only=True, carbon_stock=True, max_steps=1, review_competition=True,
    first_match=True, show=False,
)
step, = route["steps"].itertuples()
assert step.other_products and step.selectivity == "unranked"
print("Target:", step.product, "Alternatives:", step.other_products)

# Even a single Boc transfer can occur at either of two sites.
protection = octk.reaction_outcomes(
    "CNCCNCC", "mono-Boc protection of two secondary alkylamine sites",
    "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C",
)
assert len(protection["outcomes"]) == 2
print("Compare the two protected amines:", protection["outcomes"])
