"""Concerted substitutions and competing acetylide elimination."""
from xml.etree import ElementTree

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._answer_key import _arrow_panel
from organic_chemistry_toolkit._independent_review import _expect
from organic_chemistry_toolkit._mechanism_cdxml import _cdxml
from organic_chemistry_toolkit.electron_flow import _check_path, _path


def check_drawing(report, step, count):
    assert step.verified and step.independent_electrons == "pass"
    assert len(step.transfers) == count and step.electrons_per_arrow == 2
    doc = ElementTree.fromstring(_cdxml(report, step.path))
    assert [curve.get("CurveType") for curve in doc.iter("curve")] == ["8"] * count
    assert next(doc.iter("step")).get("ReactionStepAtomMap")
    for after in (False, True):
        scene = {}
        _arrow_panel(step, full=True, after=after, animation=scene)
        assert scene["image"] and not scene["single"]
        assert len(scene["tracks"]) == (0 if after else count)
        for track in scene["tracks"]:
            assert track["start"] != track["end"]
            for x, y in (track["start"], track["end"]):
                assert 0 <= x <= scene["width"] and 0 <= y <= scene["height"]


@pytest.mark.parametrize("start,key,expected", [
    ("ClCCC", "NaI", "CCCI.[Cl-]"), ("CCCl", "NaBr", "CCBr.[Cl-]"),
    ("CCCBr", "KI", "CCCI.[Br-]"), ("CCOS(C)(=O)=O", "NaI", "CCI.CS(=O)(=O)[O-]"),
    ("CCCOS(=O)(=O)c1ccc(C)cc1", "KI", "CCCI.Cc1ccc(S(=O)(=O)[O-])cc1"),
    ("CCOS(=O)(=O)C(F)(F)F", "NaBr", "CCBr.FC(F)(F)S(=O)(=O)[O-]"),
    ("O1C[C@H](OS(C)(=O)=O)CCC1", "NaSMe", "O1C[C@@H](SC)CCC1.CS(=O)(=O)[O-]"),
    ("C[C@@H](OS(C)(=O)=O)CC", "NaSPh", "C[C@H](Sc1ccccc1)CC.CS(=O)(=O)[O-]"),
])
def test_incoming_and_departing_anions(start, key, expected):
    result = octk.predict_reaction(start, key, "acetone")
    audit, = result["audit"]["independent"]
    assert audit["mechanism"] == audit["atoms"] == audit["charge"] == "pass"
    if "@" in start:
        assert audit["stereo"] == "pass"
    flow = octk.generate_mechanism(start, key, solvent="acetone", show=False)
    step, = flow["steps"].itertuples()
    assert Chem.CanonSmiles(step.after) == Chem.CanonSmiles(expected)
    (anion, attack), (bond, leaving) = step.transfers
    assert attack[0] == anion and bond == (attack[1], leaving)
    assert anion == Chem.MolFromSmiles(start).GetNumAtoms()
    check_drawing(flow, step, 2)


def test_corrupt_sulfonate_site_and_departing_charge():
    m = Chem.MolFromSmiles("CCCOS(C)(=O)=O")
    row, = octk.predict_reaction(m, "NaI", "acetone")["candidates"].itertuples()
    assert _expect(row._replace(sites={1: (0, 1)}), [m], "NaI")[0] is None
    path = _path(m, "NaI", row)
    path[0][-1].GetAtomWithIdx(3).SetFormalCharge(0)
    with pytest.raises(ValueError, match="ledger"):
        _check_path(path, row.products, 2)


def test_acetylide_proton_vs_carbon():
    report = octk.generate_mechanism("CCCBr", "NaCCH", solvent="dry THF", show=False)
    prediction = octk.predict_reaction("CCCBr", "NaCCH", solvent="dry THF")
    assert prediction["favored_groups"] == [("C#CCCC",)]
    assert prediction["minor_groups"] == [("C=CC",)]
    assert report["candidates"].products.tolist() == prediction["candidates"].products.tolist()
    paths = {s.mechanism: s for s in report["steps"].itertuples()}
    assert Chem.CanonSmiles(paths["SN2"].after) == Chem.CanonSmiles("C#CCCC.[Br-]")
    assert Chem.CanonSmiles(paths["E2"].after) == Chem.CanonSmiles("C#C.C=CC.[Br-]")
    check_drawing(report, paths["SN2"], 2)
    check_drawing(report, paths["E2"], 3)
    methyl = octk.generate_mechanism("CBr", "NaCCH", show=False)
    assert methyl["steps"].mechanism.tolist() == ["SN2"]


@pytest.mark.parametrize("start,key,medium", [
    ("N#[N+]c1ccccc1", "KI", ""), ("CC(C)(C)COS(C)(=O)=O", "NaI", "acetone"),
    ("CCBr", "NaCCH", "water"), ("CC(C)OS(C)(=O)=O", "NaBr", "DMF"),
])
def test_no_inapplicable_replay(start, key, medium):
    assert octk.generate_mechanism(start, key, solvent=medium, show=False)["steps"].empty
