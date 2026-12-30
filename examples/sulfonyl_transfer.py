"""Track the oxygen in two substitutions and compare pyrrole acetylation sites."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    anhydride = "O=S(=O)(C(F)(F)F)OS(=O)(=O)C(F)(F)F"
    report = octk.reaction_outcomes(
        "[18OH]c1ccccc1", "phenol triflation with triflic anhydride", anhydride)
    group, = report["outcomes"]
    print("Attack at sulfur:", group)
    assert any("[18O]" in x and "c1ccccc1" in x for x in group)

    report = octk.reaction_outcomes(
        "CNC", "secondary alkylamine substitution with primary mesylate", "CCC[18O]S(C)(=O)=O")
    group, = report["outcomes"]
    print("Attack at carbon:", group)
    assert "CCCN(C)C" in group and any("[18OH]" in x for x in group)

    route = octk.plan_retrosynthesis(
        "CC(=O)c1cccn1S(=O)(=O)CC", ["CCS(=O)(=O)Cl", "c1cc[nH]c1", "CC(=O)OC(C)=O"],
        stock_only=True, carbon_stock=True, review_competition=True, strict_stereo=True,
        max_steps=2, max_nodes=30, forward_depth=1, first_match=True, show=False)
    first, second = route["steps"].itertuples()
    print("Isolate:", first.product)
    print("Requested site:", second.product, "Other possibility:", second.other_products)
    assert second.selectivity == "unranked" and len(second.other_products) == 1
