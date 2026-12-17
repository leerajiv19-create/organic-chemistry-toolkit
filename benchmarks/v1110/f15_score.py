"""Score frozen first-pass data; supplied chemistry is a separate explicit run."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from rdkit import Chem


HERE = Path(__file__).resolve().parent
FIRST_SHA = "4da2dca0cb17149c7ee01fc63886eb6c67bca21ec6bbafefbbe8088c2340c941"


def load(name):
    with (HERE / name).open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def canonical(smiles, stereo=True):
    mol = Chem.MolFromSmiles(smiles)
    if not mol or not mol.GetNumAtoms():
        raise ValueError(smiles)
    return Chem.MolToSmiles(mol, isomericSmiles=stereo)


def supplied(inputs):
    from organic_chemistry_toolkit import predict_reaction, reagent_reference
    supported = set(reagent_reference().reagent)
    results = {}
    for ref in inputs:
        if ref["reagent"] not in supported:
            entry = dict(status="no profile", products=[], favored=[])
        else:
            result = predict_reaction(ref["substrate"], ref["reagent"], solvent=ref["solvent"])
            entry = dict(status=result["status"], products=result["candidates"].products.tolist(),
                         favored=result["favored_groups"])
        results[ref["case"]] = entry
    return results


def compare(expected, prediction, prefix):
    actual = {canonical(".".join(group)) for group in prediction.get("products", [])}
    favored = {canonical(".".join(group)) for group in prediction.get("favored", [])}
    skeleton = lambda group: {canonical(s, False) for s in group}
    return {prefix + "_" + k: int(v) for k, v in {
        "attempted": bool(actual), "connectivity": skeleton(expected) <= skeleton(actual),
        "included": expected <= actual, "exact": expected == actual,
        "ranked": bool(favored), "favored": favored == expected,
    }.items()}


def score(inputs, manual, retest=None):
    raw = (HERE / "f15_first.json").read_bytes()
    if hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() != FIRST_SHA:
        raise ValueError("First pass differs from freeze")
    scan = json.loads(raw)
    if retest:
        current = json.loads(retest.read_bytes())
        def inventory(data):
            return [(e["paper"], e["sha256"], [p["page"] for p in e["pages"]]) for e in data["exams"]]
        if inventory(current) != inventory(scan):
            raise ValueError("Different papers or page order")
        scan = current
    refs = [row for i in (1, 2, 3) for row in load(f"f15_exam{i}.csv")]
    keys = {row["case"]: row for row in refs}
    assert len(keys) == len(inputs) == len(refs) == 15
    assert set(keys) == set(manual) == {r["case"] for r in inputs}
    by_page = defaultdict(list)
    for ref in inputs:
        by_page[ref["exam"], int(ref["page"])].append(ref["case"])
    observed = {}
    pages = 0
    for exam in scan["exams"]:
        for page in exam["pages"]:
            pages += 1
            cases = by_page[exam["paper"][-1], page["page"]]
            found = page["rows"]
            if not found and cases in (["3-5a"], ["3-5c"]):
                continue
            assert len(cases) == len(found), (cases, found)
            observed.update(zip(cases, found))
    assert pages == 24 and (retest or len(observed) == 13)
    for ref in inputs:
        case = ref["case"]
        key = keys[case]
        substrate = canonical(ref["substrate"])
        assert substrate == canonical(key["substrate"]), (case, substrate, key["substrate"])
        expected = {canonical(s) for s in key["products"].split(";")}
        row = observed.get(case, {})
        fill = row.get("fill", "")
        correct = bool(fill) and canonical(fill) == substrate
        profile = row.get("profile")
        matched = profile == [ref["reagent"], ref["solvent"], ""]
        if not retest:
            assert not row.get("products") or (correct and matched), case
        yield dict(case=case, detected=int(bool(row)), conditions=int(matched),
                   incorrect_conditions=int(bool(profile) and not matched),
                   correct_fill=int(correct), wrong_fill=int(bool(fill) and not correct),
                   correct_preview=int(substrate in {canonical(s) for s in row.get("readings", []) if s}),
                   **compare(expected, row, "auto"), **compare(expected, manual[case], "supplied"),
                   supplied_status=manual[case]["status"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predict-supplied", action="store_true")
    parser.add_argument("--retest", type=Path, nargs=2, metavar=("SCAN", "SUPPLIED"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    inputs = load("f15_inputs.csv")
    if args.predict_supplied:
        results = supplied(inputs)
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(results, stream, indent=2)
            stream.write("\n")
    else:
        scan, manual = args.retest or (None, HERE / "f15_supplied.json")
        results = list(score(inputs, json.loads(manual.read_text()), scan))
        with args.output.open("x", encoding="utf8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
        print({k: sum(r[k] for r in results) for k, v in results[0].items() if isinstance(v, int)})
