"""Compare development prompts without combining those scores with blind results."""
import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
METRICS = ("correct_fill", "wrong_fill", "included", "full_exact", "ranked", "favored_exact", "picker_exact")


def load(*names):
    rows = {}
    for name in names:
        with (ROOT / name).open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                key = row.get("panel", "f14" if Path(name).name.startswith("f14_") else "f13"), row["case"]
                assert key not in rows
                rows[key] = row
    return rows


def totals(rows):
    counts = {key: sum(int(row[key]) for row in rows.values()) for key in METRICS}
    # The 54-prompt widget runner requires exactly the inventoried row
    # counts before scoring. Only F13 has an explicit detection column.
    counts["detected"] = sum(int(row.get("detected", 1)) for row in rows.values())
    return counts


if __name__ == "__main__":
    original = load("major-f15.csv", "major-f16.csv", "major-spring.csv")
    earlier = load("workups-fall.csv", "workups-spring.csv")
    assert len(original) == 54 and earlier.keys() == original.keys()
    changed = [key for key in earlier if earlier[key] != original[key]]
    print("Changed previous picker rows:", changed)
    baseline = load("f13_scores.csv")
    current = load("f13_workups_scores.csv")
    assert len(current) == 9 and current.keys() == baseline.keys()
    print("Before:", totals(original | baseline))
    print("After: ", totals(earlier | current))
    expanded = earlier | current | load("f14_arrows_scores.csv")
    assert len(expanded) == 78
    print("Including Fall 2014 development:", totals(expanded))
    joined = earlier | current | load("f14_joined_scores.csv")
    assert joined.keys() == expanded.keys()
    print("Joined and chiral rows:", totals(joined))
    assert {key for key in joined if joined[key] != expanded[key]} == {("f14", "2-5A"), ("f14", "3-7A")}
    assert not changed
    if (ROOT / "geometry54.csv").is_file():
        geometry = load("geometry54.csv", "f13_workups_scores.csv", "f14_joined_scores.csv")
        assert geometry.keys() == joined.keys()
        differences = {key: [name for name, value in row.items() if joined[key][name] != value]
                       for key, row in geometry.items() if row != joined[key]}
        print("Geometry replay changed fields:", differences)
        print("Geometry replay:", totals(geometry))
