"""Score a frozen Fall 2016 paper scan separately from reviewed and supplied inputs."""

import argparse
import csv
from pathlib import Path

from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from exam_pilot import structures


HERE = Path(__file__).parent
BLOCKS = {"1": (4, "abcd"), "2": (3, "abcde"), "3": (4, "abcde")}
CONDITIONS = {
    "1a": ("HBr", ""), "1b": ("HCl", ""), "1c": ("H2/Pd-C", ""), "1d": ("H2O/H+", "water"),
    "2a": ("Br2", ""), "2b": ("Br2", ""), "2c": ("H2/Pt-C", ""),
    "2d": ("Br2", ""), "2e": ("Br2", ""),
    "3a": ("NaN3", "DMSO"), "3b": ("NaOEt", "EtOH"), "3c": ("ICH2ZnI/ether", "ether"),
    "3d": ("NaOtBu", "tBuOH"), "3e": ("NaOtBu", "tBuOH"),
}


def load(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def align(scan, missing):
    aligned = {}
    for exam, (page, letters) in BLOCKS.items():
        rows = [r for r in scan if r["paper"] == "51DWF16ex" + exam
                and int(r["page"]) == page and int(r["row"])]
        cases = [exam + letter for letter in letters if exam + letter not in missing]
        if len(cases) != len(rows):
            raise ValueError(f"Visually check alignment on exam {exam} and specify --missing")
        aligned.update(zip(cases, rows))
    return aligned


def compare(expected, actual):
    def connectivity(group):
        return {Chem.CanonSmiles(s, useChiral=False) for s in group}

    return (int(connectivity(expected) <= connectivity(actual)),
            int(expected <= actual), int(expected == actual))


def score(scan, missing):
    rows = align(scan, missing)
    # Predict every distinct preview before reading the answer file.
    reports = {}
    for case, row in rows.items():
        if row["profile"]:
            for smi in set(row["previews"].split(";")) - {""}:
                reports[case, smi] = predict_reaction(smi, row["profile"], solvent=row["solvent"],
                                                       second=row["partner"] or None,
                                                       product_formula=row.get("formula", ""))
    for ref in load(HERE / "f16_key.csv"):
        case = ref["case"]
        reagent, medium = CONDITIONS[case]
        substrate = Chem.CanonSmiles(ref["input"])
        expected = {Chem.CanonSmiles(s) for s in ref["products"].split(";")}
        row = rows.get(case, {})
        readings = set(row.get("previews", "").split(";"))
        fill = next(iter(readings)) if len(readings) == 1 else ""
        conditions = (row.get("profile") == reagent and not row.get("partner")
                      and row.get("solvent", "").lower() == medium.lower())
        auto = {Chem.CanonSmiles(s) for s in row.get("products", "").split(";") if s}
        preview = reports.get((case, substrate)) if conditions else None
        supplied = predict_reaction(substrate, reagent, solvent=medium)
        result = dict(case=case, detected=int(bool(row)), conditions=int(conditions),
                      correct_fill=int(fill == substrate), wrong_fill=int(bool(fill) and fill != substrate),
                      correct_preview=int(substrate in readings))
        for label, group in (("auto", auto if conditions and fill == substrate else set()),
                             ("review", structures(preview["candidates"].products) if preview else set()),
                             ("supplied", structures(supplied["candidates"].products))):
            for metric, value in zip(("connectivity", "included", "exact"), compare(expected, group)):
                result[label + "_" + metric] = value
        result["supplied_favored"] = int(expected == structures(supplied["favored_groups"]))
        result["supplied_products"] = ";".join(sorted(structures(supplied["candidates"].products)))
        yield result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scan", type=Path)
    parser.add_argument("--missing", nargs="*", default=[])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = list(score(load(args.scan), args.missing))
    with args.output.open("x", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print({k: sum(row[k] for row in results) for k in results[0] if isinstance(results[0][k], int)})
