from itertools import permutations

import pytest

from organic_chemistry_toolkit._exam_concepts import _concept
from organic_chemistry_toolkit._exam_questions import _questions


def _pdf(*lines):
    """An empty first page, then independent selectable text objects."""
    pytest.importorskip("pypdfium2")
    stream = "".join(f"BT /F 12 Tf {x} {y} Td <{s.encode().hex()}> Tj ET\n" for x, y, s in lines)
    objects = [
        "<< /Type /Catalog /Pages 2 0 R >>",
        "<< /Type /Pages /Kids [3 0 R 4 0 R] /Count 2 /MediaBox [0 0 612 792] >>",
        "<< /Type /Page /Parent 2 0 R >>",
        "<< /Type /Page /Parent 2 0 R /Resources << /Font << /F 5 0 R >> >> /Contents 6 0 R >>",
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
        f"<< /Length {len(stream)} >>\nstream\n{stream}endstream",
    ]
    doc = "%PDF-1.4\n"
    offsets = []
    for i, obj in enumerate(objects, 1):
        offsets.append(len(doc))
        doc += f"{i} 0 obj\n{obj}\nendobj\n"
    start = len(doc)
    doc += "xref\n0 7\n0000000000 65535 f \n"
    doc += "".join(f"{offset:010} 00000 n \n" for offset in offsets)
    return (doc + f"trailer\n<< /Root 1 0 R /Size 7 >>\nstartxref\n{start}\n%%EOF").encode()


def test_numbered_prompts_and_page_bounds():
    data = _pdf((60, 720, "Page 2 of 2"), (60, 680, "4. A) Show the resonance contributors"),
                (60, 664, "and mark the charges. (4 pts)"), (60, 600, "B) What is the hybridization?"),
                (60, 500, "5. Provide the mechanism and draw the products."),
                (60, 460, "1) BH3, THF"), (60, 444, "2) H2O2"))
    assert _questions(data, 1) == []
    assert _questions(data, 2) == [
        ("4A", "resonance", "Show the resonance contributors and mark the charges. (4 pts)", []),
        ("4B", "hybridization", "What is the hybridization?", []),
        ("5", "mechanism", "Provide the mechanism and draw the products.", []),
    ]
    for page in (0, 3):
        with pytest.raises(ValueError):
            _questions(data, page)


def test_new_concept_prompts_offer_empty_editable_forms():
    data = _pdf((60, 700, "1. Rank these bases in order of basicity."),
                (60, 630, "2. Which carbocation is most stable?"),
                (60, 560, "3. Which rings are aromatic?"))
    assert [(task, structures) for _, task, _, structures in _questions(data, 2)] == [
        ("basicity", []), ("carbocation stability", []), ("aromaticity", [])]


def test_geometry_restores_alcohol_order_and_prompt_boundaries():
    data = _pdf((60, 730, "8. Order these alcohols by increasing acidity in water."),
                (60, 590, "9. Draw a hydrogen bond."), (60, 510, "10. Rank the electrophiles."),
                (145, 690, "CH3OH"), (250, 690, "CH3CH2OH"), (60, 690, "(CH3)2CHOH"),
                (360, 690, "(CH3)3COH"), (60, 460, "CH3Br"))
    rows = _questions(data, 2)
    assert [r[0] for r in rows] == ["8", "9", "10"]
    assert rows[0][1] == "acidity"
    assert [r[3] for r in rows] == [["CC(C)O", "CO", "CCO", "CC(C)(C)O"], [], []]


def test_choices_do_not_override_stem_and_wrapped_subpart():
    data = _pdf((60, 700, "3. What is the function of this catalyst?"),
                (60, 680, "i. It stabilizes an intermediate."),
                (60, 600, "b. The carbon shown is planar."),
                (60, 580, "What is its hybridization?"))
    assert [(r[0], r[1]) for r in _questions(data, 2)] == [("3", "other"), ("3B", "hybridization")]


@pytest.mark.parametrize("solvent,extra", [("water", ""), ("water", "CH3OH"),
                                            ("water", "ClCH2OH"), ("DMSO", "(CH3)3COH")])
def test_no_inferred_missing_or_unsupported_alcohol(solvent, extra):
    data = _pdf((50, 700, f"3. Rank the alcohols by acidity in {solvent}."),
                (50, 600, "CH3OH CH3CH2OH (CH3)2CHOH " + extra))
    assert _questions(data, 2)[0][3] == []


def test_additional_row_blocks_even_an_otherwise_complete_set():
    data = _pdf((50, 700, "1. Rank the alcohols by acidity in water."),
                (50, 600, "CH3OH CH3CH2OH (CH3)2CHOH (CH3)3COH"),
                (50, 550, "CF3CH2OH"))
    assert _questions(data, 2)[0][3] == []


def test_qualitative_aqueous_series_preserves_input_spelling():
    for order in permutations(["OC", "OCC", "CC(O)C", "OC(C)(C)C"]):
        result = _concept("acidity", list(order))
        assert "In water, increasing acidity: OC(C)(C)C < CC(O)C < OCC < OC." in result
        assert "hydration" in result
    assert "No acidity ranking" in _concept("acidity", ["CO", "CCO", "CC(C)O", "CCCCO"])


def test_dashboard_uses_printed_order_and_clears_question_on_page_change():
    from datetime import datetime, timezone
    from organic_chemistry_toolkit import dashboard

    def walk(w):
        yield w
        for child in getattr(w, "children", ()):
            yield from walk(child)

    data = _pdf((50, 700, "3. Rank the alcohols by acidity in water."),
                (50, 600, "CH3OH CH3CH2OH (CH3)2CHOH (CH3)3COH"))
    ui = dashboard("Problems")
    tabs = ui.children[1]
    fields = {w.description: w for w in walk(tabs.children[tabs.selected_index]) if hasattr(w, "description")}
    fields["Choose drawing"].value = (dict(name="page.pdf", content=memoryview(data), size=len(data),
                                           type="application/pdf", last_modified=datetime.now(timezone.utc)),)
    fields["Index exam PDF"].click()
    fields["Drawing page"].value = 2
    assert fields["Exam page"].value == 2
    fields["Find exam questions"].click()
    fields["Load selected question"].click()
    assert fields["Problem text"].value.endswith("CO; CCO; CC(C)O; CC(C)(C)O")
    fields["Open problem"].click()
    assert "CC(C)(C)O < CC(C)O < CCO < CO" in ui.last_result["answer"]
    fields["Exam page"].value = 1
    assert not fields["Exam question"].options
