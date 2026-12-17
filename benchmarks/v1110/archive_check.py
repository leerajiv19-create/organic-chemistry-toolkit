"""Validate the local 3451 pairs or freeze a paper-only reaction reader pass."""

import argparse
import csv
from pathlib import Path

import pypdfium2 as pdf

from exam_inventory import ROOT, inspect_file


ARCHIVE = ROOT / "CU3451"
BASE = "https://orgchemboulder.com/Examarchives/"


def inventory():
    papers = sorted((ARCHIVE / "Papers").glob("*.pdf"))
    keys = {p.name for p in (ARCHIVE / "Keys").glob("*.pdf")}
    if not papers or keys != {p.stem + "k.pdf" for p in papers}:
        raise ValueError("Missing or unmatched files")
    known = {r["sha256"] for r in csv.DictReader(
        Path(__file__).with_name("exam-inventory.csv").read_text(encoding="utf8").splitlines())}
    for paper in papers:
        for path in (paper, ARCHIVE / "Keys" / (paper.stem + "k.pdf")):
            pages, _, digest = inspect_file(path)
            if not pages or digest in known:
                raise ValueError(f"Empty or duplicate: {path}")
            known.add(digest)
            yield dict(paper=paper.stem, role=path.parent.name, pages=pages, sha256=digest,
                       url=BASE + paper.stem.split("ex")[0] + "/" + path.name)


def scan(term):
    from organic_chemistry_toolkit import predict_reaction
    from organic_chemistry_toolkit._reaction_rows import _conditions, _rows, reader
    from organic_chemistry_toolkit._spectrum_image import _page

    for paper in sorted((ARCHIVE / "Papers").glob("*.pdf")):
        if paper.stem.split("ex")[0] != term:
            continue
        data = paper.read_bytes()
        with pdf.PdfDocument(data) as doc:
            pages = len(doc)
        for number in range(1, pages + 1):
            rows = list(_rows(_page(data, number), with_hints=True))
            for i, item in enumerate(rows or [None], 1):
                result = dict(paper=paper.stem, page=number, row=i if item else 0,
                              profile="", solvent="", partner="", formula="", previews="", products="", status="no row")
                if item:
                    _, image, top, bottom, hint = item
                    result["formula"] = hint
                    try:
                        _, conditions = _conditions(top, bottom)
                        result["status"] = "review conditions"
                        if conditions:
                            reagent, solvent, partner = conditions
                            result.update(profile=reagent, solvent=solvent, partner=partner)
                            readings = reader._printed_readings(image, True)
                            result.update(previews=";".join(readings), status="review substrate")
                            if readings and readings[0] and len(set(readings)) == 1:
                                report = predict_reaction(readings[0], reagent, solvent=solvent,
                                                          second=partner or None, product_formula=hint)
                                result.update(status=report["status"], products=";".join(sorted(
                                    {".".join(group) for group in report["candidates"].products})))
                    except ValueError:
                        result["status"] = "review input"
                yield result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--term", help="Scan only the specified term, e.g. 51DWF16. Omit to validate PDFs.")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output file")
    records = list(scan(args.term) if args.term else inventory())
    if not records:
        parser.error("No papers found")
    with args.output.open("x", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
