import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._sequence_engine import (
    _EXAMPLES,
    _ISOLATE,
    _NET_GRIGNARD,
    _simulate_sequence,
)


def _one(start, *steps):
    path, = _simulate_sequence(start, steps)["branches"]
    return path


def test_explicit_intermediate_and_proton_balance():
    branches = _simulate_sequence("CC=O", ["ethylmagnesium bromide"])["branches"]
    assert len(branches) == 2 and all(b["status"] == "needs workup" for b in branches)
    net = _one("CC=O", "ethylmagnesium bromide then H3O+")
    assert net["status"] == "complete" and net["history"][0]["kind"] == "net"
    report = _simulate_sequence(*next(iter(_EXAMPLES.values())))
    path, = json.loads(json.dumps(report, allow_nan=False))["branches"]
    assert path["status"] == "complete"
    assert [e["balance"]["omitted"] for e in path["history"][1:]] == ["[Mg+]Br", "O"]
    assert [(e["kind"], e["products"], e["charges"]) for e in path["history"]] == [
        ("net", ["CC=O"], [0]), ("alkoxide", ["CC(C)[O-]"], [-1]), ("workup", ["CC(C)O"], [0])]
    pending = _one("CC=O", "CH3MgBr")
    assert pending["status"] == "needs workup"
    assert _one("CC=O", "CH3MgBr", "PCC")["failed_step"] == 2
    addition = {"reagent": "CH3MgBr", "equivalents": 2}
    assert _one("CC=O", addition, {"reagent": "H3O+", "equivalents": 1})["failed_step"] == 2
    assert _one("CC=O", addition, "H3O+")["history"][-1]["required_equivalents"] == 2


def test_face_branches_and_limit():
    args = ("CCC=O", ["CH3MgBr", "H3O+"])
    paths = _simulate_sequence(*args)["branches"]
    assert {p["products"][0] for p in paths} == {"CC[C@H](C)O", "CC[C@@H](C)O"}
    assert all(not p["history"][0]["favored"] for p in paths)
    limited = _simulate_sequence(*args, max_branches=1)
    assert limited["truncated"] and limited["omitted_candidates"] == 1
    assert limited["branches"][0]["status"] == "complete"


def test_partner_and_net_distinction():
    step = {"reagent": "Grignard", "partner": "CC[Mg]Br"}
    assert _one("C=O", step, "H3O+")["products"] == ["CCCO"]
    net = _one("C=O", dict(step, reagent=_NET_GRIGNARD))
    assert net["history"][0]["kind"] == "net"
    assert net["products"] == ["CCCO"]
    assert _one("CC=O", "Grignard")["status"] == "stopped"
    assert _one("CCO", "H3O+")["status"] == "stopped"


@pytest.mark.parametrize("start,step", [
    ("CCO", "CH3MgBr"), ("OCCC=O", "CH3MgBr"), ("CC(=O)OC", "CH3MgBr"),
    ("CC=O", {"reagent": "CH3MgBr", "solvent": "water"}),
    ("CC=O", {"reagent": "CH3MgBr", "equivalents": 0.5}),
    ("CCO", {"reagent": "PCC", "equivalents": 1}),
    ("CC=O", {"reagent": "Grignard", "partner": "methane"}),
])
def test_unsupported_stops_without_fabricating_product(start, step):
    path = _one(start, step)
    assert path["failed_step"] == 1 and not path["history"] and "products" not in path


def test_input_bounds_and_grouped_coproducts():
    with pytest.raises(ValueError):
        _simulate_sequence("ethanol", ["PCC"])
    with pytest.raises(ValueError):
        _simulate_sequence("CCO", ["PCC"] * 13)
    with pytest.raises(ValueError):
        _simulate_sequence("CCO", [{"reagent": "PCC", "temperature": "nan"}])
    path = _one("CC=CC", "O3/Me2S", "NaBH4")
    assert path["failed_step"] == 2
    assert path["history"][0]["products"] == ["CC=O", "CC=O"]


def test_editor_run_edit_and_inspect():
    w = pytest.importorskip("ipywidgets")
    from organic_chemistry_toolkit._sequence_view import _sequence_view

    results, sent = [], []
    shared = {"result_callback": results.append, "structure_picker": lambda _: w.VBox(),
                  "send_to": lambda *args: sent.append(args)}
    view = _sequence_view(w, shared, lambda cls, label, **kw: cls(description=label, **kw),
                          lambda label, icon, primary=False: w.Button(description=label),
                          lambda *children: w.HBox(children))

    def find(label, root=view):
        if getattr(root, "description", "") == label:
            yield root
        for child in getattr(root, "children", ()):
            yield from find(label, child)

    run = next(find("Run sequence"))
    run.click()
    assert results[-1]["branches"][0]["products"] == ["CC(C)O"]
    list(find("Open in Workspace"))[2].click()
    assert sent == [("CC(C)[O-]", "Workspace")]
    list(find("Remove"))[-1].click()
    assert results[-1] is None
    run.click()
    assert results[-1]["branches"][0]["status"] == "needs workup"
    next(find("Add step")).click()
    list(find("Reagent"))[-1].value = "H3O+"
    next(find("Starting SMILES")).value = "CCCO"
    run.click()
    next(find("Inspect branch")).value = 1
    assert len(results[-1]["branches"]) == 2
    assert all(Chem.MolFromSmiles(path["products"][0]) for path in results[-1]["branches"])
    next(find("Sequence example")).value = "Ester → isolated acid → amide"
    next(find("Load sequence")).click()
    run.click()
    branch, = results[-1]["branches"]
    assert branch["products"] == ["CCCC(=O)NC"]
    assert branch["history"][1]["source_products"] == branch["history"][0]["products"]
    next(find("Isolate SMILES")).value = "CCO"
    assert results[-1] is None
    run.click()
    assert results[-1]["branches"][0]["failed_step"] == 3


@pytest.mark.parametrize("start,selected,wrong", [
    ("CCOC(=O)[C@H](C)CC", "O=C(O)[C@H](C)CC", "O=C(O)[C@@H](C)CC"),
    ("CCOC(=O)[13CH2]C", "O=C(O)[13CH2]C", "O=C(O)CC"),
])
def test_isolation_requires_exact_structure_from_same_branch(start, selected, wrong):
    def isolate(smiles):
        return _one(start, "NaOH then HCl", {"reagent": _ISOLATE, "partner": smiles})

    accepted = isolate(selected)
    assert accepted["products"] == [Chem.CanonSmiles(selected)]
    assert "CCO" in accepted["history"][0]["products"]
    assert isolate(wrong)["failed_step"] == 2
    assert _one(start, "NaOH then HCl", "SOCl2/acid")["failed_step"] == 2


def test_isolation_cannot_replace_workup_or_dry_a_reaction_solvent():
    acid = {"reagent": _ISOLATE, "partner": "CCC(=O)O"}
    base = {"reagent": "NaOH", "solvent": "water"}
    assert _one("CCOC(=O)CC", base, acid)["failed_step"] == 2
    assert _one("CCOC(=O)CC", base, dict(acid, partner="CCC(=O)[O-]"))["failed_step"] == 2
    assert _one("CC=O", "CH3MgBr", dict(acid, partner="CC(C)O"))["failed_step"] == 2
    for solvent in ("water", "MeOH", "THF/H2O"):
        step = {"reagent": "SOCl2/acid", "solvent": solvent}
        path = _one("CCOC(=O)CC", "NaOH then HCl", acid, step)
        assert path["failed_step"] == 3 and "dry" in path["reason"]
