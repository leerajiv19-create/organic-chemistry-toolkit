"""Optional: rebuild the page/coverage index from the supplied PDF using Poppler."""

import csv
from collections import Counter
from pathlib import Path
import re
import subprocess
import sys


def index(pdf):
    text = subprocess.check_output(["pdftotext", "-layout", "-enc", "UTF-8", str(pdf), "-"]).decode("utf8")
    chapter = None
    entries = {}
    for page, content in enumerate(text.split("\f"), 1):
        heading = re.search(r"Suggested solutions for Chapter\s*(\d+)", content, re.I)
        if heading:
            chapter = int(heading[1])
        for marker in re.finditer(r"^\s*P\s*R\s*O\s*B\s*L\s*E\s*M\s*(\d[ \t]*\d?)", content, re.M):
            number = int("".join(marker[1].split()))
            key = chapter, number
            if not chapter or key in entries or number > 1 and (chapter, number-1) not in entries:
                raise ValueError(f"Check problem marker on PDF page {page}")
            entries[key] = page
    if len(entries) != 444 or set(c for c, _ in entries) != set(range(2, 43)):
        raise ValueError("Different edition or extraction: inspect numbering before updating.")
    return entries


def counts(file):
    counter = Counter()
    with file.open(encoding="utf8") as stream:
        for row in csv.DictReader(stream):
            if row["reference"].startswith("S"):
                m = re.match(r"S[\d-]+ (\d+)\.(\d+)", row["reference"])
                counter[int(m[1]), int(m[2])] += 1
    return counter


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    manual = here.parents[1] / "test problems + data" / "CHMC42 Text Solutions Manual.pdf"
    problems = index(sys.argv[1] if len(sys.argv) > 1 else manual)
    paired, extra = counts(here / "results.csv"), counts(here / "extension.csv")
    assert (paired | extra).keys() <= problems.keys()
    with (here / "manual-index.csv").open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["chapter", "problem", "pdf_start", "paired_checks", "extension_checks", "coverage"])
        for key, page in problems.items():
            writer.writerow([*key, page, paired[key], extra[key],
                             "selected probes" if paired[key] or extra[key] else "not tested"])
    print(len(paired | extra), "of", len(problems), "problems sampled")
