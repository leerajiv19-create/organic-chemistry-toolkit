"""Operation transfer, hidden named paths, product provenance and failure controls."""

from copy import deepcopy
from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._role_engine import _KEY
from organic_chemistry_toolkit._role_review import _endpoint
from organic_chemistry_toolkit._sequence_engine import _simulate_sequence

_INVERT = "mesyl chloride, triethylamine then sodium acetate in DMF then water, NaOH, heat"
_EXTEND = "1. TsCl, Et3N 2. KCN 3. KOH, water, reflux 4. H3O+"


@pytest.mark.parametrize("source,label,expected,count", [
    ("C[C@H](O)CC", _INVERT, "C[C@@H](O)CC", 6),
    ("C[C@@H](O)CC", _INVERT, "C[C@H](O)CC", 6),
    ("CC[C@H](O)CC[C@H](C)CC", _EXTEND, "CC[C@@H](C(=O)O)CC[C@H](C)CC", 12),
    ("CCCCBr", "NaCN then NaOH, heat, water", "CCCCC(=O)[O-]", 9),
    ("CCC=O", "NaBH4, MeOH then MsCl, Et3N then KCN", "CCCC#N", 5),
    ("CCCO", "TsCl, Et3N then [Na+].CCCCCCC[S-]", "CCCCCCCSCCC", 3),
    ("CCCO", "MsCl, Et3N then [O-]CC[C@H](C)CC.[K+]", "CCCOCC[C@H](C)CC", 3),
    ("CCCO", "MsCl, triethylamine then potassium azide", "CCCN=[N+]=[N-]", 3),
    ("CCO", "MsCl, Et3N then [Na+].CCC[O-] in DMF", "CCCOCC", 3),
    ("CCO", "TsCl, Et3N then sodium n-propoxide", "CCCOCC", 3),
])
def test_composed_transfers(source, label, expected, count):
    target = Chem.CanonSmiles(expected)
    mol = Chem.MolFromSmiles(source)
    reversed_input = Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms())))),
                                      canonical=False)
    for text in {source, reversed_input}:
        report = predict_reaction(text, label, enumerate_faces=True)
        assert report["reagent"] == _KEY
        assert not report["favored_groups"] and not report["minor_groups"]
        assert report["candidates"].products.tolist() == [(target,)]
        audit, = report["audit"]["independent"]
        assert audit["net_balance"] == audit["mechanism"] == "pass"
        assert "fail" not in audit.values()
        replay = generate_mechanism(text, label, show=False)
        assert len(replay["steps"]) == count, replay["notes"]
        steps = replay["steps"]
        assert steps.mapped_after.tolist()[:-1] == steps.mapped_before.tolist()[1:]
        assert set(steps.independent_electrons) == {"pass"}


def test_same_nitrogen_different_carbon_skeleton():
    prefix = "MsCl, Et3N then "
    tail = " then LAH then water"
    for donor, expected in (("KCN", "CCCCN"), ("NaN3", "CCCN")):
        label = prefix + donor + tail
        result = _simulate_sequence("CCCO", [label])
        path, = result["branches"]
        assert path["status"] == "complete" and path["products"] == [expected]
        if donor == "NaN3":
            assert "N#N" in path["history"][0]["changes"]["coproducts"]


def test_hide_combined_profile(monkeypatch):
    from organic_chemistry_toolkit import _cyanide_stages, prediction

    label = "TsCl, Et3N then NaCN then LiAlH4 then H3O+"
    for key in _cyanide_stages._CHAINS:
        monkeypatch.delitem(prediction._profiles, key)
        monkeypatch.delitem(prediction._alias_index, prediction._normalize(key))
    monkeypatch.setattr(_cyanide_stages, "_chain_key", lambda _: None)
    monkeypatch.setattr(_cyanide_stages, "_compose", lambda *_: pytest.fail("Used dedicated sequence"))
    report = predict_reaction("CC[C@H](O)CCC", label)
    assert report["reagent"] == _KEY
    assert report["candidates"].products.tolist() == [(Chem.CanonSmiles("CC[C@@H](CN)CCC"),)]
    assert len(generate_mechanism("CC[C@H](O)CCC", label, show=False)["steps"]) == 7


def test_reject_forged_intermediate_and_mapping():
    mol = Chem.MolFromSmiles("CC[C@@H](O)CCC")
    candidate, = predict_reaction(mol, _EXTEND)["candidates"].itertuples()
    for field, value in (("mapped_after", ""), ("coproducts", ()), ("site", (9, 1)), ("product", "CC#N")):
        changes = deepcopy(candidate.changes)
        changes["steps"][1][field] = value
        row = SimpleNamespace(changes=changes, sites=candidate.sites, products=candidate.products)
        assert _endpoint(mol, row)[0] is None
    for field, value in (("role_label", _INVERT), ("net_inputs", "O"), ("coproducts", ())):
        changes = deepcopy(candidate.changes)
        changes[field] = value
        assert _endpoint(mol, candidate._replace(changes=changes))[0] is None
    assert _endpoint(mol, candidate._replace(products=("CCC",)))[0] is None


@pytest.mark.parametrize("label", [
    "MsCl, Et3N then KCN, water then LiAlH4 then H3O+",
    "MsCl, Et3N then NaN3 then LAH", "MsCl, Et3N then [K+].CCCC[S-].O",
    "MsCl, Et3N then NaCN, DMF, DMSO", "MsCl, Et3N then [Na+].CC(C)(C)[O-]",
    "MsCl, Et3N then [Na+].CCC[O-] in water", "MsCl, Et3N then [Na+].CCC[O-], DMF, DMSO",
    "TsCl, Et3N then sodium acetate then water, heat, NaOH, mystery",
])
def test_unconsumed_components(label):
    with pytest.raises(ValueError, match="Unsupported"):
        predict_reaction("CCCO", label)


@pytest.mark.parametrize("source", ["OCCO", "CC(C)(C)CO", "CC(C)(C)O", "OC1CCCCC1", "[13CH3]CCO"])
def test_competing_and_unsupported_sites(source):
    result = predict_reaction(source, _INVERT)
    assert result["candidates"].empty and result["status"] != "no reaction"


def test_chain_length_donor_and_stage_roles():
    for n in (4, 6, 9):
        label = f"1. CH3(CH2){n}MgCl, ether 2. aqueous acidic workup"
        report = predict_reaction("CC=O", label)
        assert Chem.CanonSmiles(report["resolved_partner"]) == Chem.CanonSmiles("C" * (n + 1) + "[Mg]Cl")
        assert report["candidates"].products.tolist() == [(Chem.CanonSmiles("C" * (n+1) + "C(O)C"),)]
        components = report["reactivity"]["components"]
        assert {s["stage"] for s in components if s["role"] == "proton donor"} == {2}
        assert any("carbon donor" in s["role"] for s in components)
