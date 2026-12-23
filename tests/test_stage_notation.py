import pytest

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


@pytest.mark.parametrize("label", [
    "(i) DIBAL-H, −78 °C (ii) water",
    "1) DIBAL-H, −78 °C 2) water",
    "i. DIBAL-H at -78 C; ii. water",
    "DIBAL-H, −78 °C, followed by water",
])
def test_first_stage_temperature_reaches_worked_answer(label):
    _, data = _parse_problem(f"Substrate: CCC(=O)OCC\nReagent: {label}")
    report, text, _ = _worked_reaction(data)
    assert label in text
    assert report["resolved_temperature"] == -78
    assert report["candidates"].products.tolist() == [("CCC=O",)]
    with pytest.raises(ValueError, match="Conflicting temperature"):
        predict_reaction("CCC(=O)OCC", label, temperature=20)


@pytest.mark.parametrize("label", [
    "(I) sodium hydride (II) ethyl bromide", "i) NaH; ii) EtBr",
    "NaH followed by EtBr", "1. NaH then 2. EtBr", "NaH; then EtBr",
])
def test_ordered_ether_formation(label):
    assert predict_reaction("CCCO", label)["candidates"].products.tolist() == [("CCCOCC",)]


@pytest.mark.parametrize("label", [
    "(i) NaH (iii) EtBr", "i) NaH i) EtBr", "(i) NaH (2) EtBr", "ii) NaH iii) EtBr",
    "i) NaH ii) iii) EtBr", "NaH followed by EtBr followed by acid",
    "(i) DIBAL-H (ii) water, 25 °C", "1) DIBAL-H at −78 °C 2) water, 20 °C",
    "EtBr followed by NaH", "NaH followed by", "1.0 NaH 2. EtBr",
])
def test_incomplete_or_ambiguous_sequence(label):
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction("CCCO", label)
