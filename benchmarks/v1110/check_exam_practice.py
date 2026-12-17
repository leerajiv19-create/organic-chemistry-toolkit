"""Check additional exam practice against archived keys and the live picker."""

from collections import Counter

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._exam_practice import _exam_questions
from organic_chemistry_toolkit._reaction_view import _answer_summary
from f15_score import canonical, load


def check():
    panels = {
        "Fall 2015": ("f15_exam2.csv", "f15_exam3.csv"),
        "Fall 2016": ("f16_key.csv",),
        "CHEM 3371": ("exam_extended_key.csv",),
        "Spring 2018": ("exam_key.csv",),
    }
    keys = {(panel, row["case"]): row for panel, files in panels.items()
            for name in files for row in load(name)}
    conditions = {
        "Fall 2015": {r["case"]: r for r in load("f15_inputs.csv")},
        # Fall 2016 has one question block per paper, indexed from row 1 = a.
        "Fall 2016": {r["paper"][-1] + chr(96 + int(r["row"])): r
                      for r in load("f16_pathways_scan.csv") if r["profile"]},
        "CHEM 3371": {r["case"]: r for r in load("exam-pathways-transfer.csv")},
        "Spring 2018": {r["case"]: r for r in load("exam-pathways-dashboard.csv")},
    }
    original = {"Fall 2015": {"1-5a", "3-2a", "3-2b", "3-5c"}, "Fall 2016": {"2a", "2b"},
                "CHEM 3371": {"10a"}, "Spring 2018": {"14d"}}
    questions = _exam_questions()
    assert len({q.source for q in questions}) == len(questions) == 32
    counts = Counter()
    ranked = 0
    for q in questions:
        panel, case = q.source.removeprefix("Exam · ").rsplit(" ", 1)
        assert case not in original[panel], q.source
        key = keys[panel, case]
        inputs = conditions[panel][case]
        assert q.substrate == (key.get("input") or key["substrate"]), q.source
        if "substrate" in inputs:
            assert canonical(q.substrate) == canonical(inputs["substrate"]), q.source
        assert (q.reagent, q.solvent, q.partner) == (
            inputs.get("reagent") or inputs["profile"], inputs["solvent"], inputs.get("partner", "")
        ), q.source
        assert "." not in key["products"] and q.answers == tuple(key["products"].split(";")), q.source
        expected = Counter((canonical(s),) for s in key["products"].split(";"))
        assert all(n == 1 for n in expected.values()), q.source

        # Practice supplies no formula hint, even when the original paper had one.
        report = predict_reaction(q.substrate, q.reagent, q.solvent, second=q.partner or None)
        assert q.major, q.source
        _answer_summary(report)
        actual = Counter(tuple(map(canonical, group)) for group in report["displayed_groups"])
        assert actual == expected, (q.source, actual, expected)
        ranked += bool(report["favored_groups"])
        counts[len(expected)] += 1
    print(f"{len(questions)} exact displays; {sum(k * v for k, v in counts.items())} groups; "
          f"{ranked} ranked; questions by group count: {dict(sorted(counts.items()))}")


if __name__ == "__main__":
    check()
