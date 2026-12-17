"""Check offline practice adaptations against the existing course and manual records."""

import ast
import csv
from pathlib import Path

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._practice_reactions import _reaction_library
from f15_score import canonical, load


def textbook_records():
    folder = Path(__file__).resolve().parents[1] / "textbooks"
    for name in ("chapters7-12-results.csv", "chapters13-18-audited-results.csv",
                 "chapters19-21-final-results.csv", "chapters22-24-final-results.csv"):
        with (folder / name).open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                if row["metric"] == "candidate" and row["status"] == "match":
                    yield row["reference"].split()[-1], ast.literal_eval(row["input"]), row["expected"]


def check():
    manual = set(textbook_records())
    exams = {"Fall 2015": ("f15_exam1.csv", "f15_exam2.csv", "f15_exam3.csv"), "Fall 2016": ("f16_key.csv",),
             "CHEM 3371": ("exam_extended_key.csv",), "Spring 2018": ("exam_key.csv",)}
    keys = {(source, row["case"]): row for source, names in exams.items()
            for name in names for row in load(name)}
    questions = _reaction_library()
    for question in questions:
        report = predict_reaction(question.substrate, question.reagent, question.solvent,
                                  second=question.partner or None)
        groups = (report["favored_groups"] if question.major else []) or report["candidates"].products
        kind, source = question.source.split(" · ")
        panel, ref = source.rsplit(" ", 1)
        if kind == "Exam":
            row = keys[panel, ref]
            assert question.substrate == (row.get("input") or row.get("substrate"))
            expected = row["products"].split(";")
        else:
            inputs = (question.substrate, question.reagent, question.partner or None)
            expected = [s for number, data, s in manual if number == ref and data == inputs]
        assert expected and set(expected) == set(question.answers), question.source
        assert {canonical(s) for s, in groups} == {canonical(s) for s in expected}, question.source
    print(f"{len(questions)} practice examples matched archived inputs, answers and live displayed groups.")


if __name__ == "__main__":
    check()
