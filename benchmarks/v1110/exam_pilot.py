"""CU Boulder 3451 Spring 2018 Q2: cropped substrates and human-supplied conditions."""

import argparse
import csv
from pathlib import Path

from rdkit import Chem
from organic_chemistry_toolkit import coupling, predict_reaction
from organic_chemistry_toolkit._drawing_reader import _review_readings
from organic_chemistry_toolkit._spectrum_image import _page


ROOT = Path("test problems + data/Exams")
# Local paper, page, substrate box at 144 dpi, reagent or guided template, partner.
INPUTS = {
    "13a": (4, (165, 318, 344, 457), "HCl", ""),
    "13b": (4, (165, 543, 327, 685), "HCl", ""),
    "13c": (4, (139, 748, 390, 943), "BH3", ""),
    "13d": (4, (162, 1043, 330, 1188), "HBr", ""),
    "13e": (4, (148, 1278, 315, 1426), "Br2", ""),
    "14a": (3, (150, 304, 318, 489), "ethylene glycol/H+", ""),
    "14b": (3, (141, 515, 325, 643), "imine formation", "CN"),
    "14c": (3, (141, 722, 325, 852), "enamine formation", "CNC"),
    "14d": (3, (129, 953, 360, 1085), "H2/Pd-C", ""),
    "14e": (3, (130, 1181, 358, 1303), None, ""),
}


def predict(case, substrate, reagent, partner):
    if not substrate or not reagent:
        return [], []
    if partner:
        result = coupling(substrate, partner, reagent, return_details=True)
        return result["outcomes"], result["major_outcomes"]
    solvent = "water" if case == "13b" else "CHCl3" if case in {"13a", "13d", "13e"} else ""
    result = predict_reaction(substrate, reagent, solvent=solvent)
    return result["candidates"].products.tolist(), result["favored_groups"]


def run():
    pages = {}
    for case, (page, box, reagent, partner) in INPUTS.items():
        paper = case[:-1]
        if (paper, page) not in pages:
            pages[paper, page] = _page((ROOT / f"{paper}.pdf").read_bytes(), page)
        readings = _review_readings(pages[paper, page].crop(box), True)
        substrate = readings[0] if len(set(readings)) == 1 else ""
        candidates, favored = predict(case, substrate, reagent, partner)
        yield case, substrate, candidates, favored


def structures(groups):
    return {Chem.CanonSmiles(".".join(group)) for group in groups}


def score(predictions):
    with Path(__file__).with_name("exam_key.csv").open(encoding="utf8") as stream:
        keys = {row["case"]: row for row in csv.DictReader(stream)}
    assert keys.keys() == INPUTS.keys()
    for case, substrate, candidates, favored in predictions:
        key = keys[case]
        expected = {Chem.CanonSmiles(s) for s in key["products"].split(";")}
        actual, preferred = structures(candidates), structures(favored)
        def skeletons(values):
            return {Chem.CanonSmiles(s, useChiral=False) for s in values}
        yield dict(case=case, substrate=substrate, read_exact=int(substrate == Chem.CanonSmiles(key["input"])),
                   connectivity=int(skeletons(expected) <= skeletons(actual)),
                   all_exact_included=int(expected <= actual), exact_set=int(expected == actual),
                   favored_set=int(expected == preferred), candidates=";".join(sorted(actual)),
                   favored=";".join(sorted(preferred)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a fresh output path")
    predictions = list(run())  # finish inference before reading the key
    rows = list(score(predictions))
    with args.output.open("x", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for column in ("read_exact", "connectivity", "all_exact_included", "exact_set", "favored_set"):
        print(column, sum(row[column] for row in rows), "/", len(rows))
