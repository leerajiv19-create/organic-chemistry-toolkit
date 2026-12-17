"""Development replay. No course pages or prompts are saved."""

from collections import Counter
import csv
from pathlib import Path

import pypdfium2 as pdf
from rdkit import Chem

from organic_chemistry_toolkit._answer_key import _Part, _pdf
from organic_chemistry_toolkit._exam_sheet import _index_pdf
from organic_chemistry_toolkit._paper_scan import _scan
from organic_chemistry_toolkit._practice_reactions import _reaction_library, _comparison
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


# Keep gaps explicit so losing one supported case cannot be hidden by gaining another.
_GAPS = {
    "Spring 2018 14d", "Fall 2015 2-2d", "Fall 2015 3-2e", "Fall 2016 1c",
    "Fall 2016 2c", "Fall 2016 3e",
}


def _inspect(parts, pages=()):
    with pdf.PdfDocument(_pdf(parts, pages)) as document:
        text = " ".join(page.get_textpage().get_text_range() for page in document)
        assert "Worked exam answers" in text
        assert "Arrow drawing unavailable" not in text
        print(len(document), "PDF pages;", Counter(p.state for p in parts),
               sum(len(p.figures) for p in parts), "figure panels")


def _audit_steps(report):
    """Reparse the displayed structures independently of the replay engine."""
    def inventory(smiles):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        elements = Counter((a.GetAtomicNum(), a.GetIsotope()) for a in mol.GetAtoms())
        charge = Chem.GetFormalCharge(mol)
        return elements, charge, sum(a.GetAtomicNum() for a in mol.GetAtoms()) - charge

    last = {}
    for step in report["worked_steps"]:
        assert inventory(step.before) == inventory(step.after), step
        assert inventory(step.after)[1:] == (step.charge, step.electrons)
        if step.path in last:
            assert Chem.CanonSmiles(last[step.path]) == Chem.CanonSmiles(step.before), step
        last[step.path] = step.after
    for number, after in last.items():
        expected = report["candidates"].iloc[number-1].products
        assert Counter(map(Chem.CanonSmiles, expected)) <= Counter(
            Chem.CanonSmiles(after).split(".")), (number, after, expected)
    if report["mechanism_status"] == "complete":
        assert set(last) == set(range(1, len(report["candidates"])+1))


def practice():
    parts, statuses, steps = [], Counter(), 0
    surfaces = 0
    gaps = set()
    for q in _reaction_library():
        draft = f"Substrate: {q.substrate}\nReagent: {q.reagent}"
        if q.solvent:
            draft += "\nSolvent: " + q.solvent
        if q.partner:
            draft += "\nPartner: " + q.partner
        if q.major:
            draft += "\nRequest: major product"
        report, _, _ = _worked_reaction(_parse_problem(draft)[1])
        assert _comparison(q, report) == "Displayed products match the reference.", q.source
        _audit_steps(report)
        if q.reagent in {"H2/Pd-C", "H2/Pt-C"}:
            assert len(report["surface_paths"]) == len(report["candidates"]) > 0
            assert not report["worked_steps"]
            surfaces += len(report["surface_paths"])
        if q.reagent == "Mg then water":
            assert report["mechanism_status"] == "partial" and len(report["worked_steps"]) == 1
        if report["mechanism_status"] != "complete":
            gaps.add(q.source.removeprefix("Exam · "))
        statuses[report["mechanism_status"]] += 1
        steps += len(report["worked_steps"])
        part = _Part(0, q.source, "", draft)
        part.review()
        part.run()
        assert part.state in ("Calculated", "Limited"), (part.label, part.explanation)
        parts.append(part)
    print(len(parts), "matched displays;", statuses, steps, "verified steps")
    assert gaps == _GAPS, {"lost or new": gaps - _GAPS, "resolved": _GAPS - gaps}
    assert statuses["complete"] >= 42 and len(parts) >= 48
    print(surfaces, "checked surface paths (separate from arrow replay)")
    _inspect(parts)


def paper():
    path = Path(__file__).resolve().parents[2] / "test problems + data/Exams/CU3451/Papers/51ZTF14ex2.pdf"
    data = path.read_bytes()
    pages, parts = [], []
    for _, n in _index_pdf(data):
        pages.append(n)
        rows = _scan(data, n)
        for row in rows or [("Inspect page", "", "", b"")]:
            part = _Part(n, *row)
            parts.append(part)
            try:
                part.review()  # Simulate accepting parseable drafts, without any corrections.
            except ValueError:
                continue
            part.run()
        print(n, [(p.label, p.state) for p in parts if p.page == n])
    _inspect(parts, pages)
    with Path(__file__).with_name("f14_key.csv").open(encoding="utf8") as stream:
        refs = [r for r in csv.DictReader(stream) if r["case"].startswith("2-")]
    results = Counter()
    for part in parts:
        if not part.label.startswith("Reaction row "):
            continue
        _, fields = _parse_problem(part.draft)
        record, = [r for r in refs if int(r["page"]) == part.page
                   and Chem.CanonSmiles(r["substrate"]) == fields["substrate"]]
        refs.remove(record)
        assert (record["profile"], record["solvent"], "") == (
            fields["reagent"], fields.get("solvent", ""), fields.get("partner", ""))
        report, _, _ = _worked_reaction(fields)
        def groups(rows):
            return {tuple(sorted(Chem.CanonSmiles(s) for s in row)) for row in rows}
        expected = groups(s.split(".") for s in record["products"].split(";"))
        full = groups(report["candidates"].products)
        displayed = groups(report["displayed_groups"])
        results.update(included=int(expected <= full), full=int(expected == full),
                       displayed=int(expected == displayed))
        print(record["case"], "included", expected <= full, "exact", expected == full,
              "displayed exact", expected == displayed, "replay", report["mechanism_status"])
    assert not refs, refs
    print(results)


if __name__ == "__main__":
    paper()
    practice()
