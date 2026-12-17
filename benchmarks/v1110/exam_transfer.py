"""Additional 3371 Q2 pages: measure detection, condition routing and review burden."""

import argparse
import csv
from pathlib import Path

from rdkit import Chem
from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._drawing_reader import _printed_readings
from organic_chemistry_toolkit._reaction_rows import _rows, _conditions
from organic_chemistry_toolkit._spectrum_image import _page
from exam_pilot import ROOT, structures


def read():
    for paper, page in [(9, 3), (10, 4), (11, 4)]:
        image = _page((ROOT / f"{paper}.pdf").read_bytes(), page)
        rows = list(_rows(image, with_hints=True))
        if len(rows) != 5:
            raise ValueError(f"Check row alignment on paper {paper}: found {len(rows)} of 5")
        for index, (_, substrate, above, below, hint) in enumerate(rows):
            _, profile = _conditions(above, below)
            readings = _printed_readings(substrate, True) if profile else []
            # Run every unique preview before loading the reference structures.
            predictions = {}
            if profile:
                reagent, medium, partner = profile
                for value in sorted(set(readings) - {""}):
                    predictions[value] = predict_reaction(value, reagent, solvent=medium, second=partner or None,
                                                          product_formula=hint)
            yield str(paper) + "abcde"[index], profile, readings, predictions


def compare(observed):
    with Path(__file__).with_name("exam_extended_key.csv").open(encoding="utf8") as stream:
        refs = {r["case"]: r for r in csv.DictReader(stream)}
    for case, profile, readings, predictions in observed:
        ref = refs[case]
        substrate = Chem.CanonSmiles(ref["input"])
        expected = {Chem.CanonSmiles(s) for s in ref["products"].split(";")}
        agreed = readings[0] if len(set(readings)) == 1 else ""
        # Select the visually verified preview only in the assisted lane.
        report = predictions.get(substrate)
        actual = structures(report["candidates"].products) if report else set()
        yield dict(case=case, profile=profile[0] if profile else "", agreement=int(agreed == substrate),
                   wrong_fill=int(bool(agreed) and agreed != substrate),
                   correct_preview=int(substrate in readings), included=int(expected <= actual),
                   exact_set=int(expected == actual),
                   favored=int(bool(report) and expected == structures(report["favored_groups"])),
                   partner=profile[2] if profile else "", solvent=profile[1] if profile else "",
                   readings=";".join(readings), products=";".join(sorted(actual)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh result filename")
    results = list(compare(list(read())))
    with args.output.open("x", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
