"""Score explicit review choices on the frozen lecture crops. No source export."""

import argparse
import csv
from pathlib import Path

from rdkit import Chem
from hand_b41 import CASES as B41
from hand_b42 import CASES as B42
from organic_chemistry_toolkit._hand_labels import _read
from organic_chemistry_toolkit._handwriting import _proposals
from organic_chemistry_toolkit._spectrum_image import _page


def evaluate(course, cases):
    folder = Path("test problems + data") / ("CHM" + course)
    previous = None
    for i, (filename, page, box, kind, expected, _) in enumerate(cases, 1):
        if previous != (filename, page):
            image = _page((folder / filename).read_bytes(), page)
            previous = filename, page
        crop = image.crop(box)
        target = Chem.CanonSmiles(expected)
        if kind == "drawing":
            proposals, notes = _proposals(crop)
            print(course, i, notes, flush=True)
        else:
            _, suggestions = _read(crop)
            proposals = [(name + (" (corrected)" if correction else ""), Chem.CanonSmiles(value))
                         for name, value, correction in suggestions]
        matches = [name for name, value in proposals if value == target]
        yield dict(case=f"{course}-{i:02d}", kind=kind, expected=target, included=int(bool(matches)),
                   match=";".join(matches), choices=len(proposals),
                   proposals=";".join(f"{name}: {value}" for name, value in proposals))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh result filename.")
    rows = [r for course, cases in (("B41", B41), ("B42", B42)) for r in evaluate(course, cases)]
    for kind in ("drawing", "label", "printed"):
        subset = [r for r in rows if r["kind"] == kind]
        print(kind, sum(r["included"] for r in subset), "/", len(subset),
              "unmatched choices", sum(r["choices"] - r["included"] for r in subset))
    with args.output.open("x", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
