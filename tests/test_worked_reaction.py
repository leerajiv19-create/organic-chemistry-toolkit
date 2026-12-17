"""Worked Problems answers use the same group and path identities as Reactions."""

from rdkit import Chem

from organic_chemistry_toolkit import check_balance
from organic_chemistry_toolkit._problem import _parse_problem, _SAMPLES
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


def _answer(text):
    topic, data = _parse_problem(text)
    assert topic == "Reactions"
    return _worked_reaction(data)


def test_hot_ethoxide_major_answer_keeps_competing_mechanism():
    result, text, drawings = _answer(_SAMPLES["Predict products"] + "\nRequest: major product")
    assert result["major_answer"] == result["displayed_groups"] == [("C=CC",)]
    assert "80 °C" in text and "anti-periplanar" in text and "alternative · SN2" in text
    assert "CCOC(C)C" in text and ("C=CC", "Path 1 · favored") in drawings
    assert all("Path 2" not in label for _, label in drawings)
    assert result["mechanism_status"] == "complete"
    assert result["steps"].mechanism.tolist() == ["E2", "SN2"]
    assert result["worked_steps"] == list(result["steps"].itertuples())
    for step in result["worked_steps"]:
        assert step.action in text and step.arrow_guide in text
        assert step.mapped_before in text and step.transfers and step.electrons_per_arrow == 2
        assert step.verified and check_balance([step.before], [step.after])["balanced"]


def test_formula_cannot_select_a_major_product_or_change_the_proton_source():
    base = "Substrate: C1=CCCCC1\nReagent: HCl\nSolvent: water\nRequest: major product"
    full, _, _ = _answer(base)
    result, text, _ = _answer(base + "\nProduct formula: C₆H₁₂O")
    assert result["displayed_groups"] == [("OC1CCCCC1",)] and not result["major_answer"]
    assert "Major product unresolved" in text and "Excluded (HCl addition)" in text
    assert result["steps"].before.iloc[0] == full["steps"].before.iloc[0]
    empty, text, drawings = _answer(base + "\nProduct formula: C5H10O")
    assert "No supported product" in text and not empty["displayed_groups"]
    assert empty["steps"].empty and len(drawings) == 1


def test_competing_bromide_and_tethered_oxygen_replays():
    result, text, _ = _answer("Substrate: C=CCCCO\nReagent: Br2")
    assert result["mechanism_status"] == "complete" and result["status"] == "unranked"
    assert result["steps"].path.nunique() == len(result["displayed_groups"]) == 4
    assert "Bromide attacks" in text and "Tethered oxygen" in text


def test_partial_replay_keeps_unreplayed_candidates_and_both_configurations(monkeypatch):
    from organic_chemistry_toolkit import _dihalide_flow

    def unavailable(*args):
        raise ValueError("No verified dihalide path.")

    monkeypatch.setattr(_dihalide_flow, "_dihalide_path", unavailable)
    result, text, _ = _answer("Substrate: C=CCCCO\nReagent: Br2")
    assert result["mechanism_status"] == "partial" and result["status"] == "unranked"
    assert len(result["displayed_groups"]) == 4 and result["steps"].path.nunique() == 2
    assert "withheld" in text and "] R" in text and "] S" in text


def test_partner_and_unranked_imine_geometries():
    result, text, drawings = _answer("Substrate: CCCC=O\nReagent: primary amine/H+\nPartner: CN")
    assert drawings[1] == ("CN", "Partner")
    assert all(Chem.MolFromSmiles(s) is not None for s, _ in drawings)
    assert len(result["steps"]) == 12 and not result["favored_groups"]
    assert " E\n" in text and " Z\n" in text


def test_unavailable_replay_still_explains_sequence_and_product_checks():
    result, text, _ = _answer("Substrate: CCCCO\nReagent: PBr3 then Mg then carbonyl\n"
                             "Partner: O=Cc1ccccc1\nSolvent: ether")
    assert result["worked_steps"] == [] and "Mechanism replay: unavailable" in text
    assert "Stage 2: Grignard formation" in text and "both carbon skeletons joined" in text


def test_spatial_inversion_is_checked_separately_from_cip():
    _, text, _ = _answer("Substrate: CCC[C@H](Br)C\nReagent: NaN3\nSolvent: DMSO")
    assert "inversion confirmed" in text and "CIP label alone" in text
    assert "Net bond changes" in text and "single → no bond" in text
