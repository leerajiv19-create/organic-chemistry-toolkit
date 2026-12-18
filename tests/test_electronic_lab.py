import json
import math

import pytest
from rdkit import Chem
from organic_chemistry_toolkit import aromaticity

from organic_chemistry_toolkit._electronic import _electronic_map
from organic_chemistry_toolkit._energetics import _thermo, _transfer_ranges, _xtb


def test_distinguish_carbonyl_and_conjugate_electrophiles():
    m = Chem.MolFromSmiles("C=CC(=O)N")
    data = _electronic_map(m)
    json.dumps(data, allow_nan=False)
    sites = data["atoms"]
    assert "β site" in sites[0]["interactions"]
    assert "attenuated" in sites[2]["interactions"]
    assert "delocalized" in sites[4]["interactions"] and "donor:" not in sites[4]["interactions"]
    assert sites[2]["partial"] > sites[3]["partial"]
    assert sites[4]["contributors"] == [0, 1]
    assert not any(a.GetAtomMapNum() or a.HasProp("_GasteigerCharge") for a in m.GetAtoms())


def test_resonance_identity_and_charge_limits():
    data = _electronic_map(Chem.MolFromSmiles("CC(=O)[O-].[Na+]"))
    assert data["atoms"][2]["contributors"] == data["atoms"][3]["contributors"] == [-1, 0]
    assert data["atoms"][4]["partial"] is None and data["atoms"][0]["partial"] is not None
    assert "6 adjacent" in _electronic_map(Chem.MolFromSmiles("C[CH+]C"))["atoms"][1]["interactions"]


def test_k_and_kinetic_control_are_distinct():
    x = _thermo(25, acid=5, conjugate=10, products=(-10, -20), barriers=(45, 55))
    assert x["transfer"]["log10_K"] == 5
    assert x["transfer"]["delta_g"] == pytest.approx(-28.54, abs=.02)
    eq, rate = x["comparisons"]
    assert eq["larger"] == "B" and rate["larger"] == "A"
    assert rate["ratio"] * eq["ratio"] == pytest.approx(1)
    assert _thermo(100, barriers=(45, 55))["comparisons"][0]["ratio"] < rate["ratio"]
    assert _thermo(25, barriers=(55, 55))["comparisons"][0]["ratio"] == 1
    assert any(r["trend"] == "products" for r in _transfer_ranges(Chem.MolFromSmiles("CC(=O)O.CN")))
    assert not _transfer_ranges(Chem.MolFromSmiles("NCC(=O)O"))


@pytest.mark.parametrize("args", [dict(temp_c=-273.15), dict(temp_c=25, acid=3),
                                  dict(temp_c=25, products=(math.inf, 3)),
                                  dict(temp_c=25, products=(-8, 60), barriers=(25, 45))])
def test_invalid_cycle(args):
    with pytest.raises(ValueError):
        _thermo(**args)


def test_xtb_is_optional(monkeypatch):
    monkeypatch.setenv("PATH", "")
    with pytest.raises(ValueError, match="PATH"):
        _xtb(Chem.MolFromSmiles("CCO"))


def test_heterocycle_requires_continuous_overlap_and_free_orbital():
    def classify(s):
        return aromaticity(s, return_details=True)["classification"]

    assert classify("CCB1C=CC=CC=C1") == "aromatic"
    assert classify("C[B-]1(C)C=CC=CC=C1") == "unresolved"
    assert classify("CB1C=CCC=CC1") == "nonaromatic"
    assert classify("O1C=CC=CC=C1") == classify("S1C=CC=CC=C1") == "nonaromatic"
    assert classify("O=S1C=CC=CC=C1") == "unresolved"
