"""Score the untouched Fall 2014 predictions, with an optional supplied-profile diagnostic."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

from rdkit import Chem

ROOT = Path(__file__).resolve().parent
FIRST = "b17150a2b95bbbee1fdab4c33f35e7fe37499ef0f42532f759269abbf59560cf"


def groups(items):
    return {tuple(sorted(Chem.CanonSmiles(s) for s in group)) for group in items}


def score(supplied, retest=None):
    data = (ROOT / "f14_first.json").read_bytes()
    assert sha256(data).hexdigest() == FIRST
    exams = json.loads(data)["exams"]
    if retest:
        exams = json.loads(retest.read_bytes())["exams"]
    with (ROOT / "archive-inventory.csv").open(encoding="utf-8-sig") as f:
        papers = {r["paper"]: r["sha256"] for r in csv.DictReader(f) if r["role"] == "Papers"}
    detected = {}
    moves = {}
    concepts = {}
    assert len(exams) == 3
    for i, exam in enumerate(exams, 1):
        assert exam["paper"] == f"51ZTF14ex{i}" and exam["sha256"] == papers[exam["paper"]]
        assert [p["page"] for p in exam["pages"]] == list(range(1, 8))
        for page in exam["pages"]:
            for item in page.get("questions", []):
                if item["label"].startswith("Curved arrows "):
                    moves[i, page["page"], item["label"]] = item["report"]
                elif "report" in item:
                    concepts[i, page["page"], item["label"]] = item
            for row in page["rows"]:
                detected[i, page["page"], row["row"]] = row
    with (ROOT / "f14_key.csv").open(encoding="utf8") as f:
        refs = list(csv.DictReader(f))
    assert len({r["case"] for r in refs}) == len(refs) == 15
    for r in refs:
        case = r["case"]
        number = r["row"]
        if retest:
            number = {"2-5C": 2, "2-5D": 3, "3-7B": 1, "3-7C": 2, "3-7D": 3,
                      "3-7H": 2, "3-7I": 3}.get(case, number)
        index = int(case[0]), int(r["page"])
        if retest and case in {"2-5A", "3-7A"}:
            # Additional rows are appended after the ordinary and recovered shafts.
            extra = 3 if case == "2-5A" else 4
            if (*index, extra) in detected:
                number = extra
        row = detected.pop((*index, int(number))) if number else {}
        fill = row.get("fill")
        correct = bool(fill) and Chem.CanonSmiles(fill) == Chem.CanonSmiles(r["substrate"])
        expected = groups([s.split(".") for s in r["products"].split(";")])
        products = groups(row.get("products", []))
        favored = groups(row.get("favored", []))
        conditions = bool(r["profile"]) and (row.get("reagent"), row.get("solvent"), row.get("partner")) == (
            r["profile"], r["solvent"], "")
        if case == "3-7A":
            # The printed upper branch is sodium phenethyl alkoxide. Score the
            # anion independently; the lower tosylate alone cannot earn credit.
            actual = row.get("partner")
            pair_ok = bool(actual) and Chem.CanonSmiles(actual) == Chem.CanonSmiles("c1ccccc1CC[O-]")
            correct = correct and pair_ok
            conditions = pair_ok and (row.get("reagent"), row.get("solvent")) == ("alkoxide/OTs", "")
        if moves and case in {"1-8B1", "1-8B2"}:
            move, donor = {"1-8B1": ("elimination", "C[O-]"), "1-8B2": ("addition", "[OH-]")}[case]
            report = moves.pop((1, 7, "Curved arrows " + case[-1]), None)
            if report:
                actual, fill = report["structures"]
                correct = Chem.CanonSmiles(fill) == Chem.CanonSmiles(r["substrate"])
                conditions = report["move"] == move and Chem.CanonSmiles(actual) == Chem.CanonSmiles(donor)
                row = {"displayed": [report["products"]]}
                products = groups(row["displayed"])
        result = dict(case=case, detected=int(bool(row)), correct_fill=int(correct),
                      wrong_fill=int(bool(fill) and not correct), conditions=int(conditions),
                      included=int(correct and expected <= products), full_exact=int(correct and expected == products),
                      ranked=int(bool(favored)), favored_exact=int(correct and expected == favored),
                      picker_exact=int(correct and expected == groups(row.get("displayed", []))))
        if supplied:
            from organic_chemistry_toolkit import predict_reaction
            candidates, preferred = set(), set()
            if r["profile"] or case == "3-7A":
                report = predict_reaction(r["substrate"], r["profile"] or "alkoxide/OTs", solvent=r["solvent"],
                                          second="c1ccccc1CC[O-]" if case == "3-7A" else None,
                                          enumerate_faces=True)
                candidates = groups(report["candidates"].products)
                preferred = groups(report["favored_groups"])
            result.update(manual_included=int(expected <= candidates), manual_exact=int(expected == candidates),
                          manual_favored=int(expected == preferred), manual_ranked=int(bool(preferred)),
                          manual_products=";".join(".".join(g) for g in sorted(candidates)))
        yield result
    print("Unmatched detections:", list(detected))
    assert not moves, moves
    if concepts:
        item = concepts.pop((3, 3, "3 · acidity"))
        assert item["draft"].splitlines() == ["Task: acidity", "Structures: CC(C)(C)O; CCO; CO; CC(C)O"]
        assert "In water, increasing acidity: CC(C)(C)O < CC(C)O < CCO < CO." in item["report"]["answer"]
        print("Separate aqueous acidity check: 1/1. Unscored automatic concept reports:", list(concepts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplied", action="store_true")
    parser.add_argument("--retest", type=Path, help="Use the reviewed row order of f14_shafts.json or f14_arrows.json")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = list(score(args.supplied, args.retest))
    print({k: sum(r[k] for r in results) for k, v in results[0].items() if isinstance(v, int)})
    if args.output:
        with args.output.open("x", encoding="utf8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
