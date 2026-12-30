"""Compare acid and aldehyde routes using only the specified carbon sources."""
import organic_chemistry_toolkit as octk

for partner, count in (("CCC(=O)O", 1), ("CCC=O", 2)):
    route = octk.plan_retrosynthesis(
        "CCc1nc2ccccc2s1", ["Nc1ccccc1S", partner], stock_only=True,
        carbon_stock=True, max_steps=count, first_match=True, show=False,
    )
    assert route["found"] and len(route["steps"]) == count
    print(route["steps"][["reaction", "product", "coproducts"]].to_string(index=False))

paths = octk.generate_mechanism("CC1(C)CO1", "MeOH/H+", show=False)
print(paths["steps"][["path", "action", "independent_electrons"]])
