"""Check local PDFs without storing page content or sending files online."""

import csv
from hashlib import sha256
from pathlib import Path
import sys

import pypdfium2 as pdf


ROOT = Path("test problems + data/Exams")


def inspect_file(path):
    with pdf.PdfDocument(path) as document:
        text_pages = 0
        for page in document:
            text = page.get_textpage()
            text_pages += bool(text.get_text_bounded().strip())
            text.close()
            page.render(scale=.3).close()
            page.close()
        return len(document), text_pages, sha256(path.read_bytes()).hexdigest()


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["paper", "role", "filename", "pages", "text_pages", "sha256"])
    for paper in ("1", "2", "2a", *map(str, range(3, 15))):
        key = "31JRF24ex1k.pdf" if paper == "5" else f"{paper}answer.pdf"
        for role, name in (("exam", f"{paper}.pdf"), ("key", key)):
            writer.writerow([paper, role, name, *inspect_file(ROOT / name)])
