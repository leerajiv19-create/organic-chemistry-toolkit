"""Re-read problem 3 separately, without changing historical target structures."""

import csv
from pathlib import Path

from run import evaluate


HERE = Path(__file__).parent


def review():
    # In the drawing the substituted junction bonds directly to an aromatic
    # fusion atom. Follow that junction through the side-chain transformations.
    acid = "C1C=CCC2C1(C(=O)O)c1ccccc1C=C2"
    alcohol = "C1C=CCC2C1(CO)c1ccccc1C=C2"
    aldehyde = "C1C=CCC2C1(C=O)c1ccccc1C=C2"
    imine = "C1C=CCC2C1(C=NC1CCCC1)c1ccccc1C=C2"
    revised = {
        "3-G": (acid, alcohol),
        "3-H": (alcohol, aldehyde),
        "3-tail": (acid, imine),
        "3-endpoint": (None, imine),
    }
    for line in (HERE / "cases.txt").read_text(encoding="utf8").splitlines():
        if not line.startswith("0|3-"):
            continue
        page, case, _, stock, operation, original = line.split("|")
        if case not in revised:
            continue
        inputs, expected = revised[case]
        row = {"page": page, "case": case, "inputs": inputs or stock,
               "operation": operation, "expected": expected, "frozen_target": original}
        evaluate(row, audit=[])
        yield row


if __name__ == "__main__":
    rows = list(review())
    if len(rows) != 4:
        raise ValueError("Expected four junction review cases.")
    with (HERE / "junction-review.csv").open("w", newline="", encoding="utf8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row["case"], row["result"], row["observed"])
