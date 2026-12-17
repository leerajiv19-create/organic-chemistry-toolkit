"""Freeze all four papers through the worked-answer pipeline, without keys."""

from hashlib import sha256
import json
from pathlib import Path

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._answer_key import _Part, _inputs
from organic_chemistry_toolkit._exam_sheet import _index_pdf
from organic_chemistry_toolkit._paper_scan import _scan
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


def scan(path):
    data = path.read_bytes()
    pages = []
    for _, number in _index_pdf(data):
        entries = []
        for row in _scan(data, number):
            part = _Part(number, *row)
            entry = dict(label=part.label, state="Review")
            entries.append(entry)
            if part.label.startswith("Reaction row"):
                entry["draft"] = part.draft
            try:
                part.review()
            except ValueError:
                continue
            part.run()
            entry.update(state=part.state, explanation=part.explanation)
            if _inputs(part.draft)[0] == "Reactions" and part.state in ("Calculated", "Limited"):
                report, _, _ = _worked_reaction(_inputs(part.draft)[1])
                entry.update(products=report["candidates"].products.tolist(),
                             displayed=report["displayed_groups"], favored=report["favored_groups"],
                             replay=report["mechanism_status"])
        pages.append(dict(page=number, entries=entries))
    return dict(paper=path.stem, sha256=sha256(data).hexdigest(), pages=pages)


if __name__ == "__main__":
    root = Path("test problems + data/Exams/CU3451/Papers")
    output = Path(__file__).with_name("f10_first.json")
    if output.exists():
        raise SystemExit("Preserve the frozen results.")
    files = sorted(Path(kit.__file__).parent.glob("*.py")) + [Path(__file__)]
    hashes = {f.name: sha256(f.read_bytes()).hexdigest() for f in files}
    papers = [scan(root / f"51HYF10ex{i}.pdf") for i in range(1, 5)]
    assert all(sha256(f.read_bytes()).hexdigest() == hashes[f.name] for f in files)
    with output.open("x", encoding="utf8") as stream:
        json.dump(dict(hashes=hashes, papers=papers), stream, indent=2)
    print(sha256(output.read_bytes()).hexdigest())
