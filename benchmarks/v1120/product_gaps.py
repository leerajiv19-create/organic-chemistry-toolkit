"""Separate observed product failures without inferring their chemical cause.

Supply each rerun JSON followed by its score.py --save CSV, original first
and supplement second. The supplement also uses the frozen extra answers.
"""

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def panel(snapshot, scores, supplemental):
    data = json.loads(Path(snapshot).read_bytes())
    if supplemental:
        extra = Path(__file__).parent / "blind350_supplement" / "extra.json"
        data["answers"].update(json.loads(extra.read_bytes())["answers"])
    with open(scores, encoding="utf8", newline="") as stream:
        for row in csv.DictReader(stream):
            if not row["included"]:
                continue
            if supplemental:
                if row["state"] != "selected":
                    continue
            elif row["quarantine"] or row["unresolved"] == "True":
                continue
            answer = data["answers"][row["case"]]
            mode = answer.get("mode")
            if "error" in answer:
                yield "request error", "error"
                continue
            kind = "template" if mode == "template" else "profile"
            if row["same_set"] == "True":
                status = "equal set"
            elif row["included"] == "True":
                status = "extra outcomes"
            elif answer["candidates"]:
                status = "missing required product"
            else:
                status = "no candidates"
            yield kind, status


if __name__ == "__main__":
    original, scores, supplement, selected = sys.argv[1:]
    counts = Counter(panel(original, scores, False))
    counts.update(panel(supplement, selected, True))
    print("Scored positive product requests:", sum(counts.values()))
    for group, n in sorted(counts.items()):
        print(*group, n)
