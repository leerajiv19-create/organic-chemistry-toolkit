"""Test lecture crops without using the PDF text layer or the expected structure in OCR."""

import argparse
import csv
from pathlib import Path

from rdkit import Chem

from organic_chemistry_toolkit._drawing_reader import _review_readings, _Unreadable
from organic_chemistry_toolkit._spectrum_image import _page


def evaluate(course, cases, folder, single=False):
    previous = None
    for i, (file, page, box, kind, expected, note) in enumerate(cases, 1):
        if previous != (file, page):
            image = _page((folder / file).read_bytes(), page)
            previous = file, page
        x, y, r, b = box
        if not (0 <= x < r <= image.width and 0 <= y < b <= image.height):
            raise ValueError(f"Check {file} page {page}: {box}")
        target = Chem.CanonSmiles(expected)
        error = ""
        try:
            readings = _review_readings(image.crop(box), not single)
        except _Unreadable:
            readings = [""]
        except ValueError as exc:
            if "MolVec" in str(exc) or "Java" in str(exc):
                raise
            error = str(exc)
            readings = [""]
        proposal = readings[0] if len(set(readings)) == 1 else ""
        yield dict(case=f"{course}-{i:02d}", kind=kind, expected=target,
                   proposal=proposal, filled=int(bool(proposal)), exact=int(proposal == target),
                   included=int(target in readings), readings=";".join(readings), error=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("course", choices=["B41", "B42"])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--single", action="store_true", help="Disable Uneven lighting")
    args = parser.parse_args()
    if args.course == "B41":
        from hand_b41 import CASES
    else:
        from hand_b42 import CASES
    directory = Path("test problems + data") / ("CHM" + args.course)
    with args.output.open("x", newline="", encoding="utf8") as f:
        for i, row in enumerate(evaluate(args.course, CASES, directory, args.single)):
            if not i:
                writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            print(row["case"], row["kind"], row["exact"], row["included"], flush=True)
