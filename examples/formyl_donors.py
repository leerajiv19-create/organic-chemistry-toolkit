"""Trace the carbon supplied by DMF or by its dimethyl acetal."""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    dmf = "CN(C)[13CH]=O"
    acetal = "CO[13CH](OC)N(C)C"
    formylation = "aryl bromide metal exchange and formylation with DMF"
    arene = "CN(C)c1ccc(Br)cc1"
    result = octk.reaction_outcomes(arene, formylation, dmf)
    aldehyde, = result["outcomes"]
    print("DMF supplies the aldehyde carbon:", aldehyde)
    assert any("[13CH]=O" in s for s in aldehyde)
    assert not octk.reaction_outcomes(arene, formylation, acetal)["outcomes"]

    route = octk.plan_retrosynthesis(
        "CCOC(=O)c1[13cH]nc(N(C)C)nc1C",
        ["CCOC(=O)CC(C)=O", acetal, "N=C(N)N(C)C"],
        max_steps=2, max_nodes=30, forward_depth=0, stock_only=True,
        carbon_stock=True, strict_stereo=True, first_match=True, show=False)
    first, last = route["steps"].itertuples()
    print("DMF-DMA supplies the alkene carbon:", first.product, "plus", first.coproducts)
    print("That carbon enters the ring:", last.product, "plus", last.coproducts)
    assert first.coproducts == ("CO", "CO") and last.coproducts == ("CNC", "O")
    assert "[13cH]" in last.product
