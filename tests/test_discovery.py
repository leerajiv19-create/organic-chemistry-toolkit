"""Offline mechanism hypotheses: concrete mixture keys and independent replay."""

import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _discovery as d


def _histories(smiles, **limits):
    result = json.loads(json.dumps(d._discover(smiles, **limits)))
    found = {}
    for path in result["paths"]:
        assert d._replay(smiles, path["steps"]) == path["smiles"]
        assert all(d._audit_step(step) for step in path["steps"])
        found[path["smiles"]] = tuple(step["kind"] for step in path["steps"])
    assert result["states"] == len(found) + 1
    return found


@pytest.mark.parametrize("start, expected, kinds", [
    ("CC(=O)O.N", "CC(=O)[O-].[NH4+]", ("proton transfer",)),
    ("C#C.[NH2-]", "[C-]#C.N", ("proton transfer",)),
    ("CC=C.Br", "CC(C)Br", ("alkene protonation", "cation capture")),
    ("[2H]Br.C=C", "[2H]CCBr", ("alkene protonation", "cation capture")),
    ("CC(=O)C.[C-]#N.O", "CC(C)(O)C#N.[OH-]", ("carbonyl addition", "proton transfer")),
    ("[CH2+]C(C)C.O", "CC(C)(C)[OH2+]", ("hydride shift", "cation capture")),
    ("[CH2+]C(C)(C)C.O", "CCC(C)(C)[OH2+]", ("alkyl shift", "cation capture")),
    ("CC(C)(C)Br.O", "C=C(C)C.[Br-].[OH3+]", ("ionization", "E1")),
    ("[Na+].[OH-].[13CH3:8]Br", "O[13CH3:8].[Na+].[Br-]", ("substitution",)),
    ("C[C@H](F)CCBr.[OH-]", "C[C@H](F)CCO.[Br-]", ("substitution",)),
    ("C/C=C/CBr.[OH-]", "C/C=C/CO.[Br-]", ("substitution",)),
    ("CCBr.CC(=O)[O-]", "CCOC(C)=O.[Br-]", ("substitution",)),
    ("CC1(O)CCCCC1.Br", "CC1(Br)CCCCC1.O", ("proton transfer", "ionization", "cation capture")),
    ("CCOS(=O)(=O)C.[N-]=[N+]=[N-]", "CCN=[N+]=[N-].CS(=O)(=O)[O-]", ("substitution",)),
])
def test_graph_paths(start, expected, kinds):
    assert _histories(start, max_steps=len(kinds))[Chem.CanonSmiles(expected)] == kinds


@pytest.mark.parametrize("start, inverted", [
    ("C[C@H](Br)CC", "C[C@@H](O)CC"),
    ("Br[C@@H](C)CC", "O[C@H](C)CC"),
    ("C[C@@H](CC)Br", "C[C@H](CC)O"),
])
def test_spatial_inversion_and_unspecified_elimination_geometry(start, inverted):
    paths = _histories(start + ".[OH-]", max_steps=1)
    assert paths[Chem.CanonSmiles(inverted + ".[Br-]")] == ("substitution",)
    assert paths["CC=CC.O.[Br-]"] == ("E2",)
    assert not any("/" in s or "\\" in s for s in paths)


def test_depth_states_and_determinism():
    assert "CC(C)Br" not in _histories("CC=C.Br", max_steps=1)
    result = d._discover("CCBr.[OH-]", max_states=2)
    assert result == d._discover("CCBr.[OH-]", max_states=2)
    assert result["truncated"] and result["states"] == 2
    assert result["stop_reason"] == "max_states"


def test_trans_diaxial_restricts_regiochemistry():
    trans = _histories("C[C@H]1[C@H](I)CCCC1.CC(C)(C)[O-]", max_steps=1)
    cis = _histories("C[C@H]1[C@@H](I)CCCC1.CC(C)(C)[O-]", max_steps=1)
    more = Chem.CanonSmiles("CC1=CCCCC1.CC(C)(C)O.[I-]")
    assert more not in trans and cis[more] == ("E2",)
    assert trans[Chem.CanonSmiles("C[C@H]1C=CCCC1.CC(C)(C)O.[I-]")] == ("E2",)


def test_anti_elimination_changes_with_relative_configuration():
    for tag, slash in [("@", "\\"), ("@@", "/")]:
        start = f"CC(C)[C{tag}H](C)[C@H](Br)CC.CC[O-]"
        target = Chem.CanonSmiles(f"CC(C)/C(C)=C{slash}CC.CCO.[Br-]")
        assert _histories(start, max_steps=1)[target] == ("E2",)


def test_replay_without_enumeration_and_ledger_without_transfer(monkeypatch):
    start = "CCBr.[OH-]"
    steps = d._discover(start)["paths"][0]["steps"]
    monkeypatch.setattr(d, "_moves", None)
    assert d._replay(start, steps) == "CCO.[Br-]"
    steps[0]["after"] = "CCC"
    with pytest.raises(ValueError):
        d._replay(start, steps)
    monkeypatch.setattr(d, "_transfer", None)
    assert d._audit_step(steps[0])
    steps[0]["transfers"][0]["source"] = 0
    assert not d._audit_step(steps[0])


def test_no_implicit_reagents_or_unjustified_displacement():
    for s in ("CCO", "C=C.O", "C=CBr.[OH-]", "CC(C)(C)CBr.[OH-]", "CCF.[OH-]",
              "[O-][N+](=O)c1ccccc1.CCBr"):
        assert not d._discover(s)["paths"]
    assert ("substitution",) not in _histories("CC(C)(C)Br.[OH-]").values()
    assert ("E2",) not in _histories("BrC1CCCCC1.[OH-]").values()


@pytest.mark.parametrize("smiles", ["", "CCBr NaOH", "[CH3]", "[CH3:1][Cl:1]", "*", "C" * 60])
def test_input_errors(smiles):
    with pytest.raises(ValueError):
        d._discover(smiles)


@pytest.mark.parametrize("limits", [{"max_steps": True}, {"max_steps": 7}, {"max_states": 0}])
def test_invalid_bounds(limits):
    with pytest.raises(ValueError):
        d._discover("CCBr.[OH-]", **limits)
