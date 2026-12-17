"""Drive the actual Problems and Reactions widgets, using page numbers only."""

import argparse
import csv
from datetime import datetime, timezone
from pathlib import Path

from IPython.utils.capture import capture_output
from organic_chemistry_toolkit import dashboard
from exam_pilot import ROOT, score


def walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from walk(child)


def run(pages=(("13", 4, "13", "abcde"), ("14", 3, "14", "abcde")), *, review=False, audit=None):
    with capture_output():
        ui = dashboard("Problems")
    tabs = ui.children[1]
    problems = tabs.selected_index

    def field(name):
        return next(w for w in walk(tabs.children[tabs.selected_index])
                    if getattr(w, "description", None) == name)

    for paper, page, prefix, letters in pages:
        tabs.selected_index = problems
        data = (ROOT / f"{paper}.pdf").read_bytes()
        field("Choose drawing").value = (dict(name="exam.pdf", content=memoryview(data),
            size=len(data), type="application/pdf", last_modified=datetime.now(timezone.utc)),)
        field("Drawing page").value = page
        field("Find reaction rows").click()
        picker = field("Reaction row")
        if len(picker.options) != len(letters):
            raise ValueError(f"Check segmentation of {paper}: found {len(picker.options)} rows")
        for index, letter in enumerate(letters):
            tabs.selected_index = problems
            picker.value = index
            field("Read selected row").click()
            if review and not field("Drawing SMILES").value:
                for option in ("Preview bridge perspective", "Preview reactant pair"):
                    try:
                        preview = field(option)
                    except StopIteration:
                        continue
                    preview.click()
                    break
            requested = field("Major product requested").value
            substrate = field("Drawing SMILES").value
            reagent = field("Reagent profile").value
            medium = field("Reaction solvent").value
            partner = field("Partner SMILES").value
            candidates, favored = [], []
            visible = []
            if substrate and reagent:
                field("Problem text").value = ""
                field("Use reviewed drawing").click()
                assert field("Problem text").value
                field("Open problem").click()
                assert tabs.get_title(tabs.selected_index) == "Reactions"
                ui.last_result = None
                field("Predict reaction").click()
                result = ui.last_result
                assert result["reagent"] == reagent
                assert ("major_answer" in result) == requested
                if result.get("major_answer"):
                    assert len(field("Product").options) == sum(
                        len(g) for g in result["candidates"].query("rank == 'favored'").products)
                candidates = result["candidates"].products.tolist()
                favored = result["favored_groups"]
                if audit is not None:
                    paths = dict.fromkeys(path for _, (path, _) in field("Product").options)
                    visible = list(dict.fromkeys(candidates[path-1] for path in paths))
                    if requested:
                        assert visible == result["displayed_groups"]
            if audit is not None:
                audit[prefix + letter] = (requested, visible)
            print(prefix + letter, substrate, reagent, medium, partner, candidates, flush=True)
            yield (prefix + letter, substrate, candidates, favored), (reagent, medium, partner)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Use a fresh result path")
    predictions, conditions = zip(*run())
    rows = list(score(predictions))
    for row, (reagent, solvent, partner) in zip(rows, conditions):
        row.update(reagent=reagent, solvent=solvent, partner=partner)
    with args.output.open("x", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
