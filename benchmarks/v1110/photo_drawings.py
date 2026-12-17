"""Score manually isolated drawings in local lab scans. Never export source images."""

import argparse
import csv
from pathlib import Path

from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis
from organic_chemistry_toolkit._drawing_reader import _readings, _review_readings, _scheme, _Unreadable
from organic_chemistry_toolkit._spectrum_image import _page


# Lab, one-based PDF page, Pillow box at 144 dpi, visual reference.
CASES = [
    (1, 1, (400, 557, 526, 693), "COC(=O)c1ccccc1"),
    (1, 1, (689, 557, 821, 702), "COC(=O)c1cccc([N+](=O)[O-])c1"),
    (2, 2, (757, 162, 844, 303), "Oc1ccccc1"),
    (2, 2, (163, 957, 261, 1066), "Cc1cccc(C)c1N"),
    (2, 2, (310, 887, 451, 991), "Cc1c(Br)ccc(C)c1N"),
    (2, 2, (318, 1011, 451, 1111), "Cc1cc(Br)cc(C)c1N"),
    (2, 2, (531, 885, 719, 993), "Cc1c(Br)ccc(C)c1NC(C)=O"),
    (2, 2, (538, 1007, 719, 1111), "Cc1cc(Br)cc(C)c1NC(C)=O"),
    (2, 3, (197, 603, 356, 712), "O=Cc1cc(O)c(OC)cc1"),
    (2, 3, (438, 486, 593, 600), "O=Cc1c(Br)c(O)c(OC)cc1"),
    (2, 3, (438, 609, 593, 721), "O=Cc1cc(O)c(OC)cc1Br"),
    (2, 3, (438, 726, 593, 850), "O=Cc1cc(O)c(OC)c(Br)c1"),
    (4, 2, (148, 381, 323, 487), "Nc1ccc(O)cc1"),
    (4, 2, (360, 392, 516, 484), "CC(=O)OC(C)=O"),
    (4, 2, (654, 374, 888, 480), "CC(=O)Nc1ccc(O)cc1"),
    (4, 2, (938, 379, 1036, 470), "CC(=O)O"),
    (4, 2, (379, 758, 488, 850), "CC(N)=O"),
    (5, 2, (300, 1020, 463, 1111), "CCOC(=O)CCC(=O)OCC"),
    (5, 2, (665, 1009, 845, 1131), "CCOC(=O)C1CC(=O)C(C(=O)OCC)CC1=O"),
    (5, 2, (289, 1152, 495, 1243), "CCOC(=O)CCCCC(=O)OCC"),
    (5, 2, (719, 1155, 842, 1243), "CCOC(=O)C1CCCC1=O"),
    (5, 4, (138, 459, 420, 554), "CCOC(=O)CCCCC(=O)OCC"),
]


def crops(folder):
    pages = {}
    for i, (lab, page, box, expected) in enumerate(CASES, 1):
        if (lab, page) not in pages:
            data = (folder / f"Lab {lab}.pdf").read_bytes()
            image = _page(data, page)
            if image.size != (1190, 1684):
                raise ValueError("Unexpected PDF dimensions; check the crop coordinates.")
            pages[lab, page] = image
        yield f"L{lab}p{page}-{i:02}", pages[lab, page].crop(box), Chem.CanonSmiles(expected)


def check_scheme(folder):
    page = _page((folder / "Lab 1.pdf").read_bytes(), 1)
    sides = _scheme(page.crop((400, 557, 821, 702)))
    pair = []
    for image, case in zip(sides, CASES[:2], strict=True):
        readings = _readings(image, True)
        if set(readings) != {Chem.CanonSmiles(case[-1])}:
            raise AssertionError(f"Check arrow crop: {readings}")
        pair.append(readings[0])
    stock, target = pair
    result = plan_retrosynthesis(target, [stock], max_steps=1, carbon_stock=True,
                                review_competition=True, show=False)
    steps = result["competition"]
    print(steps[["reaction", "exact_match", "preference"]])
    assert ((steps.reaction == "aromatic nitration") & steps.exact_match).any()


def evaluate(folder, single=False):
    for case, image, expected in crops(folder):
        if single:
            try:
                value, = _readings(image, False)
            except _Unreadable:
                value = ""
            yield dict(case=case, expected=expected, proposal=value,
                       filled=int(bool(value)), exact=int(value == expected))
            continue
        high, gray, *extra = _review_readings(image, True)
        auto = high if high == gray else ""
        yield dict(case=case, expected=expected, high=high, gray=gray,
                   extra=";".join(extra), filled=int(bool(auto)), exact=int(auto == expected),
                   included=int(expected in (high, gray, *extra)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=Path("test problems + data/Spectra/Photo"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--single", action="store_true", help="Disable photo mode")
    args = parser.parse_args()
    check_scheme(args.folder)
    with args.output.open("x", newline="", encoding="utf8") as stream:
        for i, row in enumerate(evaluate(args.folder, args.single)):
            if not i:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            print(row["case"], row["filled"], row["exact"], row.get("included", ""), flush=True)
