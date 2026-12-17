"""Compare preselected original crops and simulated camera degradation, offline."""

import argparse
import csv
from io import BytesIO
from pathlib import Path

import numpy as np
from PIL import Image, ImageFilter
from rdkit import Chem

from drawing_cases import cases
from organic_chemistry_toolkit._drawing_reader import _review_readings, _Unreadable


def degraded(image):
    tilted = image.rotate(4, expand=True, fillcolor="white", resample=Image.Resampling.BICUBIC)
    gray = np.asarray(tilted.convert("L")) * np.linspace(.6, 1, tilted.width)
    stream = BytesIO()
    Image.fromarray(gray.astype("uint8")).filter(ImageFilter.GaussianBlur(.45)).save(
        stream, format="JPEG", quality=75)
    return Image.open(stream).convert("RGB")


def score(case, image, expected, photo):
    expected = Chem.CanonSmiles(expected)
    try:
        readings = _review_readings(image, photo)
    except _Unreadable:
        readings = [""]
    proposal = readings[0] if len(set(readings)) == 1 else ""
    def connectivity(smiles):
        mol = Chem.MolFromSmiles(smiles)
        Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(mol)
    return dict(case=case, mode="simulated" if photo else "original", expected=expected,
                proposal=proposal, connectivity=int(bool(proposal) and connectivity(expected) == connectivity(proposal)),
                exact=int(proposal == expected), readings=";".join(readings),
                included=int(expected in readings))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for case, image, expected in cases(args.cache):
        for photo in (False, True):
            result = score(case, degraded(image) if photo else image, expected, photo)
            rows.append(result)
            print(result, flush=True)
    with args.output.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
