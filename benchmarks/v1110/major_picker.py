"""Measure groups visible in the actual product picker separately from model rankings."""
import argparse
import csv
from pathlib import Path

from exam_rows import run
from f15_dashboard import PAGES
from f15_score import canonical, load
from exam_pilot import structures


PANELS = {
    "f15": ([(f"CU3451/Papers/51DWF15ex{i}", p, f"{i}-{q}", letters) for i, p, q, letters in PAGES],
            [f"f15_exam{i}.csv" for i in (1, 2, 3)]),
    "f16": ([(f"CU3451/Papers/51DWF16ex{i}", p, str(i), letters)
             for i, p, letters in [(1, 4, "abcd"), (2, 3, "abcde"), (3, 4, "abcde")]], ["f16_key.csv"]),
    "3371": ([(str(i), p, str(i), "abcde") for i, p in [(9, 3), (10, 4), (11, 4)]], ["exam_extended_key.csv"]),
    "s18": ([("13", 4, "13", "abcde"), ("14", 3, "14", "abcde")], ["exam_key.csv"]),
}


def score(panel):
    pages, files = PANELS[panel]
    audit = {}
    observed = list(run(pages, audit=audit))
    refs = {r["case"]: r for name in files for r in load(name)}
    assert len(observed) == len(refs) and audit.keys() == refs.keys()
    for (case, substrate, candidates, favored), _ in observed:
        requested, visible = audit[case]
        ref = refs[case]
        correct = bool(substrate) and canonical(substrate) == canonical(ref.get("input") or ref["substrate"])
        expected = {canonical(s) for s in ref["products"].split(";")}
        all_groups, shown, ranked = map(structures, (candidates, visible, favored))
        yield dict(panel=panel, case=case, major_requested=int(requested), correct_fill=int(correct),
                   wrong_fill=int(bool(substrate) and not correct), included=int(correct and expected <= all_groups),
                   full_exact=int(correct and expected == all_groups), ranked=int(bool(ranked)),
                   favored_exact=int(correct and expected == ranked), picker_exact=int(correct and expected == shown),
                   displayed=";".join(sorted(shown)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels", choices=PANELS, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh result path")
    rows = [row for panel in args.panels for row in score(panel)]
    with args.output.open("x", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print({k: sum(r[k] for r in rows) for k, v in rows[0].items() if isinstance(v, int)})
