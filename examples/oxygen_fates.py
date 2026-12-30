"""Distinguish a departing oxygen from a choice of reaction site."""
import organic_chemistry_toolkit as octk


def main():
    report = octk.reaction_outcomes(
        "CC(=[18O])c1ccccc1",
        "crossed aldol condensation of an aryl methyl ketone and aromatic aldehyde",
        "[17O]=Cc1ccccc1",
    )
    products, = report["outcomes"]
    assert "[17OH2]" in products and any("[18O]" in s for s in products)
    print("Enone and water form together:", products)

    alternatives = []
    for site in ("N", "O"):
        report = octk.reaction_outcomes(
            "Brc1ccccc1",
            f"2-pyridone or pyridazinone {site}-coupling with aryl bromide",
            "[18O]=c1cccc[nH]1",
        )
        products, = report["outcomes"]
        product, = (s for s in products if "[18O]" in s)
        alternatives.append(product)
        print(f"{site} attachment:", product)
    assert len(set(alternatives)) == 2


if __name__ == "__main__":
    main()
