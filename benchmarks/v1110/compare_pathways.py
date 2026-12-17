"""Compare automatic outcomes across the four development panels without rerunning inference."""
import csv
from pathlib import Path


HERE = Path(__file__).parent
PANELS = (
    ("F15", 15, "f15_scores.csv", "f15_pathways_scores.csv"),
    ("F16", 14, "f16_stereo_scores.csv", "f16_pathways_scores.csv"),
    ("3371", 15, "exam-stereo-transfer.csv", "exam-pathways-transfer.csv"),
    ("S18", 10, "exam-major-dashboard.csv", "exam-pathways-dashboard.csv"),
)


def panel(name, size, path):
    with (HERE / path).open(encoding="utf8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != size or len({r["case"] for r in rows}) != size:
        raise ValueError(f"Check case alignment: {path}")
    results = {}
    for r in rows:
        if name == "3371":
            # exam_transfer also scores the correct preview when the field
            # is empty. Only count products from agreed automatic readings.
            fill = int(r["agreement"])
            values = (1, fill, int(r["wrong_fill"]), fill * int(r["included"]), fill * int(r["exact_set"]))
        elif name == "S18":
            fill = int(r["read_exact"])
            values = (1, fill, int(bool(r["substrate"]) and not fill),
                      fill * int(r["all_exact_included"]), fill * int(r["exact_set"]))
        else:
            values = tuple(int(r[k]) for k in ("detected", "correct_fill", "wrong_fill", "auto_included", "auto_exact"))
        results[r["case"]] = values
    return results


if __name__ == "__main__":
    print("panel: detected, correct fill, wrong fill, all keyed included, exact set")
    before, after = [], []
    for name, size, previous, current in PANELS:
        a, b = panel(name, size, previous), panel(name, size, current)
        if a.keys() != b.keys():
            raise ValueError(f"Different case IDs: {name}")
        for case in a:
            if any(x < y if i == 2 else x > y for i, (x, y) in enumerate(zip(a[case], b[case]))):
                print("Regression:", name, case, a[case], b[case])
        print(name, list(map(sum, zip(*a.values()))), "->", list(map(sum, zip(*b.values()))))
        before.extend(a.values())
        after.extend(b.values())
    print("Total", len(after), list(map(sum, zip(*before))), "->", list(map(sum, zip(*after))))
