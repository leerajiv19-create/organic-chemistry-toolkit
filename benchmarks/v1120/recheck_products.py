"""Post-key development comparison. Never write to the frozen assessment."""

import json
from pathlib import Path

from holdout.freeze import cases, predict
from holdout.score import KEY, score

import organic_chemistry_toolkit as kit


def elimination_only(request, row):
    """The alkene prompts ask a conditional question, not for the overall winner."""
    if row["status"] == "template":
        return row
    args = {k: v for k, v in request.items() if k != "case"}
    report = kit.predict_reaction(**args, enumerate_faces=True)
    return dict(row, favored=report["preferred_elimination"] or report["favored_groups"])


def main():
    frozen = json.loads((Path(__file__).parent / "holdout/predictions.json").read_text())
    assert list(KEY) == [item["case"] for item in cases] == [item["case"] for item in frozen]
    current = [predict(item) for item in cases]
    alkene = [(item, row) for item, row in zip(cases, current)
              if score(row, KEY[row["case"]])["favored_alkene"] is not None]
    conditional = [score(elimination_only(item, row), KEY[row["case"]]) for item, row in alkene]
    print("Development only, including within-elimination preference:",
          sum(r["favored_alkene"] for r in conditional), "/", len(conditional))
    print("Original scorer below uses overall favored groups only.")
    for title, answers in [("literal", KEY), ("carbon-conserving", dict(KEY, **{"S15.1a": KEY["S15.1d"]}))]:
        print(f"Development only: {title}")
        previous, new = [[score(row, answers[row["case"]]) for row in rows] for rows in (frozen, current)]
        for metric in ("included", "set_equal", "favored_alkene", "stereo_included", "stereo_set"):
            total = sum(r[metric] is not None for r in previous)
            before, after = ({r["case"] for r in data if r[metric]} for data in (previous, new))
            print(f"{metric}: {len(before)} -> {len(after)}/{total}; "
                  f"regressions: {sorted(before - after)}; missed: "
                  f"{[r['case'] for r in new if r[metric] is False]}")


if __name__ == "__main__":
    main()
