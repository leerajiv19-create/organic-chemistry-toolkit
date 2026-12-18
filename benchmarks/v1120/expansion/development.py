"""Post-key comparison only. Never update the question set, locks or first grades."""
from collections import Counter
import json

from alkene_review import resolved
from freeze import HERE, run, verify
from score import orbits, textbook


def main():
    verify()
    frozen = json.loads((HERE / "first.json").read_text())
    held = json.loads((HERE / "screen.json").read_text())["holds"]
    answers = run(frozen["requests"])["answers"]
    book = textbook()
    hits, totals = Counter(), Counter()
    for key, (op, smiles) in frozen["requests"].items():
        if key in held:
            continue
        if key in book:
            checks = {"textbook": (book[key], answers[key])}
        else:
            checks = {"graph only": (orbits(smiles), answers[key])}
            if "C" in smiles and "=" in smiles and (expected := resolved(smiles)):
                sizes = Counter((n, h) for _, n, h in answers[key])
                checks["alkene review"] = (expected, sizes)
        for label, (want, got) in checks.items():
            totals[label] += 1
            hits[label] += got == want
            if got != want:
                print("Difference:", label, key)
    for label in totals:
        print(label, hits[label], "/", totals[label])


if __name__ == "__main__":
    main()
