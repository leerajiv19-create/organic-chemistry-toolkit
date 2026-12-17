import pytest

from organic_chemistry_toolkit._answer_key import _Part, _pdf
from organic_chemistry_toolkit._exam_questions import _questions
from organic_chemistry_toolkit._problem import _SAMPLES
from test_exam_questions import _pdf as question_pdf
from test_answer_key import _text


def _run(draft):
    part = _Part(0, "Evidence", "", draft)
    part.review()
    part.run()
    return part


def test_combined_spectrum_and_route_export():
    spectra = _run(_SAMPLES["Combined spectra"])
    route = _run(_SAMPLES["Stock to target"])
    assert spectra.state == route.state == "Calculated"
    assert spectra.figures and route.figures
    text = _text(_pdf([spectra, route]))
    assert "Candidate 1: CCOC(C)=O" in text and "1H peak 3: atom indices 1" in text
    assert "88.052430" in text and "Next check" in text
    assert "Step 1: Grignard formation" in text and "Step 2: Grignard addition" in text
    assert text.count("Forward replay: exact") == 2


def test_insufficient_evidence_is_visible():
    with pytest.raises(ValueError, match="spectrum"):
        _run("Formula: C2H6O")
    tie = _run("Candidates: CCO; COC\nMass: 46.041865")
    assert tie.state == "Limited" and "2 leading candidate" in tie.explanation
    assert _run("Candidates: CCO\nMass: 46.041865").state == "Limited"
    assert _run("Formula: C2H6O\n1H: bad").state == "Check input"


def test_stock_search_requires_specified_configuration_and_exact_inventory():
    missing = _run("CC=O.CCBr>>C[C@H](O)CC")
    assert missing.state == "Limited" and "No verified route" in missing.explanation
    assert "No reaction is required" in _run("CCO>>OCC").explanation
    assert _run("CCO>>CCCCCCC").state == "Limited"


def test_spectrum_prompt_keeps_unknown_separate_from_prediction():
    data = question_pdf((45, 700, "1. Propose a structure given the spectra below."),
                        (45, 560, "2. Predict what the 1H NMR spectrum of isopropyl propionate would look like."))
    a, b = _questions(data, 2)
    assert a[1] == "spectra" and not a[3]
    assert b[1] == "proton nmr" and b[3] == ["CCC(=O)OC(C)C"]
    part = _run("Task: proton nmr\nStructures: " + b[3][0])
    assert part.state == "Calculated" and len(part.figures) == 2
    for sites, count, split in (("5", 1, "sept"), ("1", 2, "q"), ("6, 7", 6, "d"), ("0", 3, "t")):
        assert any(line.startswith(f"Atoms {sites}: {count} H,") and line.endswith(f", {split}.")
                   for line in part.explanation.splitlines())
    assert _run("Task: proton nmr\nStructures: CC(F)(F)F").state == "Limited"
    assert _run("Task: proton nmr\nStructures: ClCl").state == "Limited"
