"""Replay the 15 inventoried prompts through dashboard widgets, without preview clicks."""
import argparse
import csv
from pathlib import Path

from exam_rows import run
from f15_score import canonical, compare, load


PAGES = [
    (1, 7, "5", "a"),
    (2, 3, "2", "abcde"), (2, 6, "4", "b"), (2, 7, "5", "a"),
    (3, 3, "2", "abcde"), (3, 7, "5", "a"), (3, 8, "5", "c"),
]


def replay():
    pages = [(f"CU3451/Papers/51DWF15ex{i}", p, f"{i}-{q}", letters) for i, p, q, letters in PAGES]
    observed = list(run(pages))
    refs = {r["case"]: r for i in range(1, 4) for r in load(f"f15_exam{i}.csv")}
    inputs = {r["case"]: r for r in load("f15_inputs.csv")}
    assert len(observed) == 15 and {pair[0][0] for pair in observed} == refs.keys()
    for (case, structure, products, favored), profile in observed:
        ref, manual = refs[case], inputs[case]
        expected = {canonical(x) for x in ref["products"].split(";")}
        correct = bool(structure) and canonical(structure) == canonical(ref["substrate"])
        matched = profile == (manual["reagent"], manual["solvent"], "")
        yield dict(case=case, structure=structure, reagent=profile[0], solvent=profile[1],
                   correct_fill=int(correct), wrong_fill=int(bool(structure) and not correct),
                   conditions=int(matched), **compare(expected, dict(products=products, favored=favored), "ui"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh output file")
    results = list(replay())
    with args.output.open("x", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print({k: sum(r[k] for r in results) for k, v in results[0].items() if isinstance(v, int)})
