"""Post-key check: replay recorded search steps without calling the planner."""

import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem

import organic_chemistry_toolkit as kit

ROOT = Path(__file__).resolve().parent / "blind350"


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf8"))


def replay(start, target, steps):
    available = {Chem.CanonSmiles(start)}
    if not 1 <= len(steps) <= 4:
        return "step budget"
    used = set()
    made = set()
    for inputs, rule, product, _ in steps:
        inputs = list(map(Chem.CanonSmiles, inputs))
        product = Chem.CanonSmiles(product)
        if not inputs or not set(inputs) <= available or product in available:
            return "unavailable input or cycle"
        report = kit.reaction_outcomes(inputs[0], rule, *inputs[1:])
        if report["blocked"] or report["invalid_outcomes"] or report["hit_match_cap"]:
            return "blocked or incomplete"
        if not any(product in map(Chem.CanonSmiles, group) for group in report["outcomes"]):
            return "product mismatch"
        available.add(product)
        used.update(inputs)
        made.add(product)
    if made - used != {Chem.CanonSmiles(target)}:
        return "unused intermediate or missing target"
    return "exact"


def main():
    for name, digest in read("lock.json").items():
        data = (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(name)
    snapshot = read("first.json")
    excluded = set(read("screen.json")["quarantine"]) | set(read("additional_flags.json"))
    results = Counter()
    hits = total = events = 0
    for case, (_, task, *args) in snapshot["requests"].items():
        if task != "route" or case in excluded:
            continue
        total += 1
        routes = defaultdict(list)
        for number, *step in snapshot["answers"][case].get("steps", []):
            routes[number].append(step)
        passed = False
        for number, steps in routes.items():
            outcome = replay(*args, steps)
            results[outcome] += 1
            if outcome == "exact":
                events += len(steps)
                passed = True
            else:
                print(case, number, outcome)
        hits += passed
    print(f"Targets {hits}/{total}; routes {dict(results)}; exact steps {events}")


if __name__ == "__main__":
    main()
