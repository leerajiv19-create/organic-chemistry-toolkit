"""Paper-only full-dashboard replay. No key or expected-answer input."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

from IPython.utils.capture import capture_output
import pypdfium2 as pdf
import organic_chemistry_toolkit as kit


def walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from walk(child)


def scan(i, term="51ZTF13", questions=False):
    name = f"{term}ex{i}"
    data = Path("test problems + data/Exams/CU3451/Papers", name + ".pdf").read_bytes()
    with pdf.PdfDocument(data) as doc:
        count = len(doc)
    with capture_output():
        ui = kit.dashboard("Problems")
    tabs = ui.children[1]
    start = tabs.selected_index

    def field(label):
        return next(w for w in walk(tabs.children[tabs.selected_index])
                    if getattr(w, "description", None) == label)

    field("Choose drawing").value = (dict(name="paper.pdf", content=memoryview(data), size=len(data),
                                          type="application/pdf", last_modified=datetime.now(timezone.utc)),)
    pages = []
    if term != "51ZTF13":
        field("Index exam PDF").click()
        topics = dict((n, label) for label, n in field("Exam page").options)
        assert len(topics) == count
    for number in range(1, count + 1):
        tabs.selected_index = start
        field("Drawing page").value = number
        rows = []
        pages.append(dict(page=number, rows=rows))
        if term != "51ZTF13":
            pages[-1]["topics"] = topics[number]
        if questions:
            field("Find exam questions").click()
            choice = field("Exam question")
            prompts = pages[-1]["questions"] = []
            for j, (label, _) in enumerate(choice.options):
                choice.index = j
                item = {"label": label}
                prompts.append(item)
                if field("Load selected question").disabled:
                    continue
                field("Problem text").value = ""
                field("Load selected question").click()
                draft = field("Problem text").value
                if not draft or any(line.rstrip().endswith(":") for line in draft.splitlines()):
                    continue
                ui.last_result = None
                field("Open problem").click()
                assert ui.last_result, label
                item.update(draft=draft, report=ui.last_result)
        field("Find reaction rows").click()
        picker = field("Reaction row")
        for index in range(len(picker.options)):
            tabs.selected_index = start
            picker.value = index
            field("Read selected row").click()
            row = dict(row=index+1, fill=field("Drawing SMILES").value,
                       reagent=field("Reagent profile").value, solvent=field("Reaction solvent").value,
                       partner=field("Partner SMILES").value, major=field("Major product requested").value,
                       products=[], favored=[], displayed=[], status="review")
            rows.append(row)
            if not row["fill"] or not row["reagent"]:
                continue
            field("Problem text").value = ""
            field("Use reviewed drawing").click()
            if not field("Problem text").value:
                row["status"] = "transfer failed"
                continue
            field("Open problem").click()
            if tabs.get_title(tabs.selected_index) != "Reactions":
                row["status"] = "open failed"
                continue
            ui.last_result = None
            field("Predict reaction").click()
            result = ui.last_result
            if not result:
                row["status"] = "prediction failed"
                continue
            assert result["reagent"] == row["reagent"]
            groups = result["candidates"].products.tolist()
            paths = dict.fromkeys(path for _, (path, _) in field("Product").options)
            row.update(status=result["status"], products=groups, favored=result["favored_groups"],
                       formula=result["product_formula"], displayed=list(dict.fromkeys(groups[n-1] for n in paths)))
        print(name, number, len(rows), flush=True)
    return dict(paper=name, sha256=sha256(data).hexdigest(), pages=pages)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--term", choices=["51ZTF13", "51ZTF14"], default="51ZTF13")
    parser.add_argument("--questions", action="store_true")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh output path")
    files = sorted(Path(kit.__file__).parent.glob("*.py"))
    result = dict(source=sha256(b"".join(f.name.encode()+f.read_bytes() for f in files)).hexdigest(),
                  runner=sha256(Path(__file__).read_bytes()).hexdigest(),
                  exams=[scan(i, args.term, args.questions) for i in (1, 2, 3)])
    with args.output.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(sha256(args.output.read_bytes()).hexdigest())
