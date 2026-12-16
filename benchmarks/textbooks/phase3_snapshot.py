"""Compare independent Boolean metrics without overwriting a frozen baseline."""

import argparse
import csv
from pathlib import Path


def snapshot(script, results, identity, metrics):
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--baseline", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = Path(script).with_suffix(".csv")
    frozen = path.with_name(path.stem + "-baseline.csv")
    header = identity + metrics
    rows = [list(map(str, row)) for row in results]
    n = len(identity)
    if not rows or any(len(r) != len(header) or set(r[n:]) - {"True", "False"} for r in rows):
        raise SystemExit("Expected a nonempty panel with Boolean metrics.")
    if not args.baseline:
        with frozen.open(encoding="utf8") as stream:
            reader = csv.reader(stream)
            if next(reader) != header:
                raise SystemExit("Baseline metrics changed.")
            previous = list(reader)
        if [r[:n] for r in previous] != [r[:n] for r in rows]:
            raise SystemExit("Inputs or targets changed; preserve the original panel.")
        for i, metric in enumerate(metrics, n):
            if any(old[i] == "True" and new[i] != "True" for old, new in zip(previous, rows)):
                raise SystemExit(f"Lost baseline match: {metric}")
            print(metric, sum(r[i] == "True" for r in previous), "->", sum(r[i] == "True" for r in rows))
    if args.verify:
        with path.open(encoding="utf8") as stream:
            if list(csv.reader(stream)) != [header] + rows:
                raise SystemExit("Phase 3 results differ from the saved snapshot.")
    else:
        target = frozen if args.baseline else path
        with target.open("x" if args.baseline else "w", newline="", encoding="utf8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
