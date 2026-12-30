"""Trace the two halves of a labelled ester across thiazole formation."""
import organic_chemistry_toolkit as octk


def main():
    stock = ["CC(=O)CCl", "CC[13C](=O)[18O]CC(N)=S"]
    result = octk.plan_retrosynthesis(
        "Cc1csc(C[18OH])n1", stock, max_steps=2, forward_depth=0,
        final_reaction="ester hydrolysis", stock_only=True, carbon_stock=True,
        first_match=True, show=False)
    ring, alcohol = result["steps"].itertuples()
    assert ring.inputs == tuple(stock)
    assert ring.product == "CC[13C](=O)[18O]Cc1nc(C)cs1"
    assert alcohol.inputs == (ring.product,)
    assert alcohol.product == "Cc1csc(C[18OH])n1"
    assert alcohol.coproducts == ("CC[13C](=O)O",)
    print("Protected thiazole:", ring.product)
    print("Alcohol:", alcohol.product)
    print("Released acid:", alcohol.coproducts[0])


if __name__ == "__main__":
    main()
