"""Check conservation, stereo and rejection of competing enol stabilization."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._carbonyl_tautomer import _path
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


@pytest.mark.parametrize("start,target", [
    ("CC/C=C/O", "CCCC=O"), ("CC/C=C\\O", "CCCC=O"),
    ("OC1=CCCCC1", "O=C1CCCCC1"), ("CCC(O)=C1CCC1", "CCC(=O)C1CCC1"),
    ("CC[C@H](C)CC(O)=C", "CC[C@H](C)CC(C)=O"),
    ("CC[C@@H](C)CC(O)=C", "CC[C@@H](C)CC(C)=O"),
    ("CCC(O)=NC", "CCC(=O)NC"),
])
def test_tautomer_shuttle(start, target):
    m = Chem.MolFromSmiles(start)
    result = kit.predict_reaction(m, "")
    assert result["favored_groups"] == [(Chem.CanonSmiles(target),)]
    row, = result["candidates"].itertuples()
    assert result["audit"]["independent"][0]["net_balance"] == "pass"
    steps = kit.generate_mechanism(m, "", show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass", "pass"]
    assert steps.iloc[0].mapped_after == steps.iloc[1].mapped_before
    assert Chem.CanonSmiles(steps.iloc[-1].after) == Chem.CanonSmiles(target + ".[OH3+]")
    with pytest.raises(ValueError):
        _path(m, row._replace(changes=dict(row.changes, coproducts=())), result["reagent"])


@pytest.mark.parametrize("start", ["CC(=O)C=C(O)C", "Oc1ccccc1", "COC=C", "OC1=CC1", "C=C(O)CC=C"])
def test_no_simple_enol_assumption(start):
    assert kit.predict_reaction(start, "enol tautomerization")["candidates"].empty


def test_protonated_enol_is_one_intermediate_not_two_resonance_steps():
    prompt = "Substrate: C/C=C(O)/CC\nReagent: H⁺"
    for request, expected, count in [("", ("CCC(=O)CC",), 2),
                                     ("\nRequest: first step", ("CCC(=[OH+])CC", "O"), 1)]:
        _, data = _parse_problem(prompt + request)
        result, _, _ = _worked_reaction(data)
        assert result["displayed_groups"] == [expected]
        assert result["steps"].independent_electrons.tolist() == ["pass"] * count
