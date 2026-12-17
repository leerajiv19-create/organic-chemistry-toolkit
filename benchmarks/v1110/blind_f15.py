"""Paper-only first pass. No key paths or reference structures are inputs."""
import argparse
import hashlib
import json
from pathlib import Path

import pypdfium2 as pdf
import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._drawing_reader import _printed_readings
from organic_chemistry_toolkit._paired_drawing import _paired_preview
from organic_chemistry_toolkit._reaction_rows import _conditions, _rows
from organic_chemistry_toolkit._spectrum_image import _page

PAPERS = Path("test problems + data/Exams/CU3451/Papers")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def scan(exam):
    name = f"51DWF15ex{exam}"
    data = (PAPERS / (name + ".pdf")).read_bytes()
    with pdf.PdfDocument(data) as document:
        count = len(document)
    result = dict(paper=name, sha256=digest(data), pages=[])
    for number in range(1, count + 1):
        image = _page(data, number, reaction_prompt=True)
        page = dict(page=number, major=image.info.get("major_product", False), rows=[])
        result["pages"].append(page)
        for index, (preview, substrate, above, below, hint) in enumerate(_rows(image, with_hints=True), 1):
            row = dict(row=index, crop=digest(preview.tobytes()), formula=hint, readings=[], pair=[],
                       profile=None, fill="", products=[], favored=[], errors=[])
            page["rows"].append(row)
            try:
                choices = _printed_readings(substrate, True)
                row["readings"] = choices
                if choices and len(set(choices)) == 1:
                    row["fill"] = choices[0]
            except (ValueError, RuntimeError, OSError) as exc:
                row["errors"].append("drawing: " + str(exc))
            try:
                _, row["profile"] = _conditions(above, below)
                if not row["profile"]:
                    row["pair"] = _paired_preview(substrate, above, below)
                    if row["pair"]:
                        row["fill"] = ""
            except (ValueError, RuntimeError, OSError) as exc:
                row["errors"].append("conditions: " + str(exc))
            if row["fill"] and row["profile"]:
                reagent, solvent, partner = row["profile"]
                try:
                    prediction = kit.predict_reaction(row["fill"], reagent, solvent=solvent,
                                                      second=partner or None, product_formula=hint)
                    row.update(status=prediction["status"], products=prediction["candidates"].products.tolist(),
                               favored=prediction["favored_groups"])
                except ValueError as exc:
                    row["errors"].append("prediction: " + str(exc))
        print(name, number, len(page["rows"]), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh output path")
    package = Path(kit.__file__).parent
    source = digest(b"".join(f.name.encode() + f.read_bytes() for f in sorted(package.glob("*.py"))))
    frozen = dict(source=source, runner=digest(Path(__file__).read_bytes()),
                  exams=[scan(i) for i in range(1, 4)])
    with args.output.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(frozen, stream, indent=2)
        stream.write("\n")
    print(digest(args.output.read_bytes()))
