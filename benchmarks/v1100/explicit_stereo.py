"""Can strict search reproduce a separately specified final stereoisomer?"""
from pathlib import Path
import csv
import runpy

import organic_chemistry_toolkit as octk


def main():
    panel = Path(__file__).resolve().parents[1] / "chemistry_steps"
    audit = runpy.run_path(str(panel / "run.py"))["audit_plans"]
    # These are pre-existing model-selected examples, not independently
    # established assignments or replacements for the original targets.
    with (panel / "variants-1.6.0-preview.csv").open(encoding="utf8") as stream:
        examples = {r["case"]: r["actual"] for r in csv.DictReader(stream)
                    if r["status"] == "target variant"}
    for line in (panel / "cases.txt").read_text(encoding="utf8").splitlines():
        if not line.startswith("0|"):
            continue
        page, case, _, stock, operation, _ = line.split("|")
        if case not in examples:
            continue
        target = examples[case]
        result = octk.plan_retrosynthesis(
            target, stock.split(","), stock_only=True, max_steps=int(operation[1:]),
            max_nodes=500, show=False,
        )
        rows = list(audit(dict(page=page, case=case, expected=target, inputs=stock,
                               operation=operation), result))
        print(case, target, result["status"], "limited:", result["limited"],
              "replayed:", len(rows), "steps:", sum(r["steps"] for r in rows), flush=True)


if __name__ == "__main__":
    main()
