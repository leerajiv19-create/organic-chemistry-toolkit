"""Where does the nitrogen of a nitrile end up?"""
import organic_chemistry_toolkit as octk


if __name__ == "__main__":
    feed = "CCC#[15N]"
    thioamide = octk.reaction_outcomes(
        feed, "nitrile addition of hydrogen sulfide to a primary thioamide", "S")
    print("Nitrogen stays:", thioamide["outcomes"])
    assert "[15NH2]" in thioamide["outcomes"][0][0]

    route = octk.plan_retrosynthesis(
        "CCC1=NCCS1", [feed, "NCCS"], stock_only=True, carbon_stock=True,
        strict_stereo=True, max_steps=1, forward_depth=0, first_match=True, show=False)
    step, = route["steps"].itertuples()
    print("Nitrogen leaves:", step.product, step.coproducts)
    assert step.coproducts == ("[15NH3]",)

    route = octk.plan_retrosynthesis(
        "C[C@H](F)CC#N", ["C[C@H](F)[C@@H](C#N)C(=O)OC"],
        stock_only=True, carbon_stock=True, strict_stereo=True, max_steps=2,
        first_match=True, review_competition=True, show=False)
    assert route["found"]
    for step in route["steps"].itertuples():
        print(step.reaction, step.product, step.coproducts)
