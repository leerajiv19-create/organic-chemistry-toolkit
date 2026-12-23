"""Exact graph, multiplicity and scope checks for aqueous-base endpoints."""

from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._base_equilibria import (
    _KEYS,
    _RETRO,
    _SUGAR,
    _endpoint,
    _predict,
    _register,
)


@pytest.mark.parametrize("conditions", ["basic aqueous solution, heat", "NaOH, water then heat",
                                        "KOH, heat, H2O"])
def test_retro_replay(conditions):
    s = "CC(=O)CC(O)(C)C"
    result = predict_reaction(s, conditions)
    assert result["candidates"].products.tolist() == [("CC(C)=O", "CC(C)=O")]
    assert not result["favored_groups"]
    steps = generate_mechanism(s, conditions, show=False)["steps"]
    assert steps.independent_electrons.tolist() == ["pass"] * 3


@pytest.mark.parametrize("conditions", ["basic aqueous solution", "NaOH, water", "water, KOH"])
def test_sugar_dispatch(conditions):
    result = predict_reaction("OCC(=O)[C@@H](O)CO", conditions)
    assert len(result["candidates"]) == 4 and not result["favored_groups"]
    assert all(a["mechanism"] == a["net_balance"] == "pass" for a in result["audit"]["independent"])


def _check(smiles, key, expected):
    original = Chem.MolFromSmiles(smiles)
    for m in (original, Chem.RenumberAtoms(original, list(reversed(range(original.GetNumAtoms())))),
              Chem.MolFromSmiles(Chem.MolToSmiles(original, canonical=False,
                                                  rootedAtAtom=original.GetNumAtoms() - 1))):
        before = Chem.MolToSmiles(m)
        notes = []
        rows = [SimpleNamespace(**d) for d in _predict(m, key, "", None, notes)]
        assert len(rows) == len(expected)
        assert any("no preference" in x.lower() for x in notes)
        assert {Chem.CanonSmiles(".".join(r.products)) for r in rows} == {
            Chem.CanonSmiles(s) for s in expected}
        for row in rows:
            assert len(row.products) == (2 if key == _RETRO else 1)
            assert row.priority == row.within == 0
            assert row.changes["base_equilibria"] == key
            graph, name, note = _endpoint(m, row, key)
            assert graph and name == row.mechanism, note
            assert Chem.MolToSmiles(graph) == Chem.CanonSmiles(".".join(row.products))
            assert CalcMolFormula(graph) == CalcMolFormula(m)
        assert Chem.MolToSmiles(m) == before


@pytest.mark.parametrize("substrate,products", [
    ("O=CC(C1CCCCC1)C(O)CC1CCCCC1", "O=CCC1CCCCC1.O=CCC1CCCCC1"),
    ("CC(=O)CC(O)(C)C", "CC(C)=O.CC(C)=O"),
    ("O=C[C@H](C)[C@H](O)CC", "CCC=O.CCC=O"),
    ("O=C[C@](CC)(C)C(O)C", "CCC(C)C=O.CC=O"),
    ("CC(=O)C[C@H](O)[C@H](C)CC", "CC(C)=O.O=C[C@H](C)CC"),
    ("O=CCCO", "CC=O.C=O"),
])
def test_retro(substrate, products):
    _check(substrate, _RETRO, [products])


@pytest.mark.parametrize("tail", ["[C@@H](O)[C@H](O)CO", "[C@H](O)[C@@H](O)CO",
                                  "CO", "C(O)[C@H](O)[C@@H](O)CO"])
def test_ketose_both_faces_and_remote_stereo(tail):
    start = "OCC(=O)[C@@H](O)" + tail
    _check(start, _SUGAR, [start, "OCC(=O)[C@H](O)" + tail,
                           "O=C[C@H](O)[C@@H](O)" + tail, "O=C[C@@H](O)[C@@H](O)" + tail])


def test_aldose_only_one_cycle():
    tail = "[C@H](O)[C@H](O)CO"
    _check("O=C[C@H](O)" + tail, _SUGAR,
           [prefix + tail for prefix in ("O=C[C@H](O)", "O=C[C@@H](O)", "OCC(=O)")])


@pytest.mark.parametrize("key,smiles", [
    (_RETRO, "COC(=O)CC(O)C"), (_RETRO, "O=CC(O)CC"), (_RETRO, "O=C1CC(O)CCC1"),
    (_RETRO, "O=CCC(O)C.O"), (_RETRO, "O=CC[13CH](O)C"),
    (_SUGAR, "OCC(=O)CO"), (_SUGAR, "O=CC(O)CCO"), (_SUGAR, "OCC(O)C(=O)C(O)CO"),
    (_SUGAR, "OCC1OC(O)C(O)C1O"), (_SUGAR, "O=CC(O)(C)C(O)CO"),
])
def test_scope(key, smiles):
    assert not _predict(Chem.MolFromSmiles(smiles), key, "water", None, [])


def test_profiles_conditions_and_site_tampering():
    profiles = {}
    _register(lambda labels, family, text, scope, example, template:
              profiles.update({labels.split("|")[0]: example}))
    assert profiles.keys() == _KEYS
    for key, example in profiles.items():
        m = Chem.MolFromSmiles(example)
        assert not _predict(m, key, "drythf", 80, [])
        if key == _RETRO:
            assert not _predict(m, key, "water", 5, [])
        row = SimpleNamespace(**_predict(m, key, "water", 80, [])[0])
        assert _endpoint(m, row, key)[0]
        row.sites[1] = row.sites[2]
        assert _endpoint(m, row, key)[0] is None
