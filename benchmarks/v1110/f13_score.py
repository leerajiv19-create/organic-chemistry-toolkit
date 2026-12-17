"""Score the immutable Fall 2013 widget run. Optional supplied chemistry is a separate diagnostic."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

from rdkit import Chem

ROOT = Path(__file__).resolve().parent
FIRST = "48c46087b0749670ced4dc6e0b45185bffdbed53e624ef8d001568358bddf80e"


def groups(items):
    return {tuple(sorted(Chem.CanonSmiles(s) for s in group)) for group in items}


def score(supplied, retest=None):
    data = (retest or ROOT / "f13_first.json").read_bytes()
    if retest is None:
        assert sha256(data).hexdigest() == FIRST
    exams = json.loads(data)["exams"]
    with (ROOT / "archive-inventory.csv").open(encoding="utf-8-sig") as f:
        papers = {r["paper"]: r["sha256"] for r in csv.DictReader(f) if r["role"] == "Papers"}
    assert len(exams) == 3
    detected = {}
    for i, exam in enumerate(exams, 1):
        assert exam["paper"] == f"51ZTF13ex{i}" and exam["sha256"] == papers[exam["paper"]]
        assert [p["page"] for p in exam["pages"]] == list(range(1, 8))
        for page in exam["pages"]:
            for row in page["rows"]:
                detected[i, page["page"], row["row"]] = row
    with (ROOT / "f13_key.csv").open(encoding="utf8") as f:
        refs = list(csv.DictReader(f))
    assert len({r["case"] for r in refs}) == len(refs) == 9
    if retest:
        # Development-only page order, checked against the actual row previews.
        profiles = {"2-5C": "BD3", "2-5F": "Hg(OAc)2 then NaBH4", "3-4A": "D2O"}
        for r, position in zip(refs, (1, 1, 2, 3, 1, 2, 1, 1, 2)):
            r["row"] = position
            r["profile"] = profiles.get(r["case"], r["profile"])
        linked = detected.pop((3, 4, 3), {})
        print("Dependent PCC box (outside denominator):", linked)
        if linked:
            assert linked["reagent"] == "BH3 then PCC" and linked["fill"] == "C=CC1CCCC1"
            assert groups(linked["displayed"]) == groups([["O=CCC1CCCC1"]])
    for r in refs:
        case = r["case"]
        row = detected.pop((int(case[0]), int(r["page"]), int(r["row"])), {}) if r["row"] else {}
        fill = row.get("fill")
        correct = bool(fill) and Chem.CanonSmiles(fill) == Chem.CanonSmiles(r["substrate"])
        expected = groups([[s] for s in r["products"].split(";")])
        products = groups(row.get("products", []))
        favored = groups(row.get("favored", []))
        conditions = bool(r["profile"]) and (row.get("reagent"), row.get("solvent"), row.get("partner")) == (
            r["profile"], r["solvent"], "")
        result = dict(case=case, detected=int(bool(row)), correct_fill=int(correct),
                      wrong_fill=int(bool(fill) and not correct), conditions=int(conditions),
                      included=int(correct and expected <= products), full_exact=int(correct and expected == products),
                      ranked=int(bool(favored)), favored_exact=int(correct and expected == favored),
                      picker_exact=int(correct and expected == groups(row.get("displayed", []))))
        if supplied:
            from organic_chemistry_toolkit import predict_reaction
            candidates, preferred = set(), set()
            if r["profile"]:
                report = predict_reaction(r["substrate"], r["profile"], solvent=r["solvent"], enumerate_faces=True)
                candidates = groups(report["candidates"].products)
                preferred = groups(report["favored_groups"])
            result.update(manual_included=int(expected <= candidates), manual_exact=int(expected == candidates),
                          manual_favored=int(expected == preferred),
                          manual_products=";".join(".".join(g) for g in sorted(candidates)))
        yield result
    print("Unmatched detections:", list(detected))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplied", action="store_true")
    parser.add_argument("--retest", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = list(score(args.supplied, args.retest))
    print({k: sum(r[k] for r in results) for k, v in results[0].items() if isinstance(v, int)})
    if args.output:
        with args.output.open("x", encoding="utf8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
