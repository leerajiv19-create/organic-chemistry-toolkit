"""Compare the same donor in electrophilic and radical conditions."""
import organic_chemistry_toolkit as octk


substrate = "COc1ccc(C)cc1"
donor = "O=C1CCC(=O)N1Br"
ring = octk.reaction_outcomes(substrate, "activated benzene ring bromination with NBS", donor)
assert ring["outcomes"] == [("COc1ccc(C)cc1Br", "O=C1CCC(=O)N1")]
print("Electrophilic substitution on the ring:", ring["outcomes"])

chain = octk.reaction_outcomes(substrate, "benzylic methyl bromination with NBS", donor)
assert chain["outcomes"] == [("COc1ccc(CBr)cc1", "O=C1CCC(=O)N1")]
print("Radical substitution on the side chain:", chain["outcomes"])

# The labelled nitrogen stays in succinimide, not in the organic target.
result = octk.plan_retrosynthesis(
    "Ic1cncn1C", ["Cn1cncc1", "O=C1CCC(=O)[15N]1I"],
    final_reaction="pyrrole or imidazole ring iodination with NIS",
    max_steps=1, forward_depth=0, stock_only=True, carbon_stock=True,
    first_match=True, review_competition=True, show=False,
)
step, = result["steps"].itertuples()
assert step.coproducts == ("O=C1CCC(=O)[15NH]1",)
print("Iodinated ring:", step.product, "Other site:", step.other_products)
