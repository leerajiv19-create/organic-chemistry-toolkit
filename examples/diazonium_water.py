"""Track labelled nitrogen and oxygen through two separate reactions."""
import organic_chemistry_toolkit as octk


def main():
    stock = ["Nc1ccc(F)cc1", "O=[15N]O", "[18OH2]"]
    result = octk.plan_retrosynthesis(
        "[18OH]c1ccc(F)cc1", stock, stock_only=True, carbon_stock=True,
        forward_depth=0, max_steps=2, first_match=True, show=False)
    ion, phenol = result["steps"].itertuples()
    assert ion.inputs == tuple(stock[:2])
    assert ion.product == "[15N]#[N+]c1ccc(F)cc1"
    assert phenol.inputs == (ion.product, stock[2])
    assert phenol.coproducts == ("N#[15N]",)
    for step in (ion, phenol):
        print(step.reaction, ":", step.inputs, "->", step.product, "+", step.coproducts)


if __name__ == "__main__":
    main()
