"""Run a stock-constrained hybrid search and inspect the replayed product."""
import argparse

import organic_chemistry_toolkit as octk


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shift-model", help="Optional local V2 proton model JSON")
    args = parser.parse_args()
    stock = ["c1cc[nH]c1", "BrCc1ccccc1"]
    plan = octk.plan_retrosynthesis(
        "c1ccc(Cn2cccc2)cc1", stock, search="hybrid", max_steps=1,
        stock_only=True, carbon_stock=True, review_competition=True,
        first_match=True, show=False,
    )
    if not plan["found"]:
        raise RuntimeError(plan["status"])
    step, = plan["steps"].itertuples()
    if step.check != "exact_match" or len(step.route_origins) != 11:
        raise RuntimeError("Incomplete forward replay or carbon trace")
    print(step.reaction, step.forward_product)
    signals = octk.predict_h_nmr(step.forward_product, solvent="CDCl3", shift_model=args.shift_model)
    if signals["H"].sum() != 11:
        raise RuntimeError("Unexpected proton count for N-benzylpyrrole")
    print(signals[["atoms", "ppm", "H", "splitting", "method"]].to_string(index=False))


if __name__ == "__main__":
    main()
