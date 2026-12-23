"""Exercise native CDXML objects, including explicit hydrogen and map readback."""

from math import dist
from xml.etree import ElementTree as ET

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism
from organic_chemistry_toolkit._mechanism_cdxml import _cdxml


@pytest.mark.parametrize("substrate,reagent,path", [
    ("[13CH3]CBr", "NaOH", 1),
    ("CCBr", "NaOH", 2),
    ("CC=O", "NaBH4", 1),
    ("CC=C", "BD3", 1),
    ("C=CC", "HBr/ROOR", 2),
    ("c1ccccc1", "Br2/FeBr3", 1),
    ("C[C@H](Br)CC", "NaOH", 1),
    ("C[C@@H](Br)CC", "NaOH", 1),
    ("F/C=C/CCBr", "NaOH", 1),
    ("F/C=C\\CCBr", "NaOH", 1),
    ("FC=CCCBr", "NaOH", 1),
])
def test_mapped_replay_readback(substrate, reagent, path):
    report = generate_mechanism(substrate, reagent, show=False)
    data = _cdxml(report, path)
    root = ET.fromstring(data.decode("utf-8"))
    rows = report["steps"].query("path == @path")
    assert len(root.findall(".//scheme/step")) == len(rows) > 0
    ids = [obj.get("id") for obj in root.iter() if "id" in obj.attrib]
    assert len(ids) == len(set(ids))
    params = Chem.SmilesParserParams()
    params.removeHs = False
    actual = iter(Chem.MolsFromCDXML(data, removeHs=False))
    for row in rows.itertuples():
        for state in (row.mapped_before, row.mapped_after):
            expected = Chem.MolFromSmiles(state, params)
            fragments = Chem.GetMolFrags(expected, asMols=True)
            observed = [next(actual) for _ in fragments]
            assert sorted(map(Chem.MolToSmiles, observed)) == sorted(map(Chem.MolToSmiles, fragments))
    assert next(actual, None) is None
    curves = root.findall(".//curve")
    assert len(curves) == sum(map(len, rows.transfers)) > 0
    assert {c.get("CurveType") for c in curves} == ({"32"} if reagent == "HBr/ROOR" else {"8"})


def test_sn2_arrow_anchors_and_readback_controls():
    report = generate_mechanism("[13CH3]CBr", "NaOH", show=False)
    data = _cdxml(report, 1)
    root = ET.fromstring(data)
    step = root.find(".//step")
    points = {int(n.get("AtomNumber")): tuple(map(float, n.get("p").split()))
              for frag in step.get("ReactionStepReactants").split()
              for n in root.findall(f".//fragment[@id='{frag}']/n")}
    # Hydroxide O4 attacks C2; the C2-Br3 bond pair moves to Br3.
    midpoint = tuple((a + b) / 2 for a, b in zip(points[2], points[3]))
    attack, departure = [list(map(float, c.get("CurvePoints").split()))
                         for c in root.findall(".//curve")]
    assert dist(attack[2:4], points[4]) < 7 and dist(attack[8:10], points[2]) < 7
    assert dist(departure[2:4], midpoint) < 2 and dist(departure[8:10], points[3]) < 7
    products = [Chem.MolToSmiles(m) for m in Chem.MolsFromCDXML(data)][-2:]
    assert products == ["[13CH3:1][CH2:2][OH:4]", "[Br-:3]"]
    for attr in ("Isotope", "ReactionStepAtomMap"):
        for obj in root.iter():
            obj.attrib.pop(attr, None)
        changed = [Chem.MolToSmiles(m) for m in Chem.MolsFromCDXML(ET.tostring(root))]
        assert changed[-2:] != products
        root = ET.fromstring(data)


def test_path_numbers_are_not_reindexed():
    report = generate_mechanism("CCBr", "NaOH", path_number=2, show=False)
    assert b"2.1  E2" in _cdxml(report, 2)
    for path in (True, 0, 1, 3, 2.0, "2"):
        with pytest.raises(ValueError, match="path"):
            _cdxml(report, path)
    with pytest.raises(ValueError, match="path"):
        _cdxml(generate_mechanism("CC=C", "Pd/C", show=False), 1)
