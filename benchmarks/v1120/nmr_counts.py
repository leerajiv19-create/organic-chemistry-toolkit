"""Freeze signal counts before consulting solutions; grade separately by nucleus."""

import argparse
import hashlib
import json
import platform
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, rdBase

SRC = Path(__file__).resolve().parents[2] / "src"
sys.path.insert(0, str(SRC))


def source_id():
    digest = hashlib.sha256()
    for path in sorted((SRC / "organic_chemistry_toolkit").rglob("*.py")):
        digest.update(path.relative_to(SRC).as_posix().encode())
        digest.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return digest.hexdigest()


def predict(requests):
    before = source_id()
    import organic_chemistry_toolkit as kit

    predictions = {}
    seen = set()
    for case, (nucleus, smiles) in requests.items():
        molecule = Chem.MolFromSmiles(smiles)
        signature = (nucleus, Chem.MolToSmiles(molecule))
        if signature in seen or nucleus not in {"C", "H"}:
            raise ValueError(case)
        seen.add(signature)
        predictor = kit.predict_c_nmr if nucleus == "C" else kit.predict_h_nmr
        try:
            table = predictor(smiles)
            total = sum(a.GetAtomicNum() == (6 if nucleus == "C" else 1)
                        for a in Chem.AddHs(molecule).GetAtoms())
            if table[nucleus].sum() != total:
                raise ValueError("Signal integrals do not sum to the atom inventory")
            predictions[case] = {"count": len(table), "integrals": sorted(map(int, table[nucleus]))}
        except (ValueError, RuntimeError, IndexError, KeyError) as exc:
            predictions[case] = {"error": str(exc)}
    if before != source_id():
        raise RuntimeError("Source changed during prediction")
    return {"requests": requests, "answers": predictions, "source_sha256": before,
            "python": platform.python_version(), "rdkit": rdBase.rdkitVersion}


def grade(snapshot, expected):
    if snapshot["requests"].keys() != expected.keys() or snapshot["answers"].keys() != expected.keys():
        raise ValueError("Question IDs differ")
    hits, totals = Counter(), Counter()
    for case, count in expected.items():
        if count is None:
            print(case, "ungraded")
            continue
        nucleus = snapshot["requests"][case][0]
        value = snapshot["answers"][case].get("count")
        totals[nucleus] += 1
        hits[nucleus] += value == count
        print(case, nucleus, "predicted", value, "expected", count)
    for nucleus in sorted(totals):
        print(nucleus, hits[nucleus], "/", totals[nucleus])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, help="request JSON for prediction, snapshot JSON for grading")
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--save", type=Path, help="create a new prediction file without reading keys")
    mode.add_argument("--grade", type=Path, help="published counts by ID (null if unresolved)")
    args = cli.parse_args()
    data = json.loads(args.input.read_bytes())
    if args.save:
        result = predict(data)
        with args.save.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(result, stream, indent=2, sort_keys=True)
            stream.write("\n")
        print(len(result["answers"]), hashlib.sha256(args.save.read_bytes()).hexdigest())
    else:
        grade(data, json.loads(args.grade.read_bytes()))
