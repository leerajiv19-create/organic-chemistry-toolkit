import pytest

from organic_chemistry_toolkit._approach import _approach


@pytest.mark.parametrize("tag, expected", [("@", {7}), ("@@", {2, 7})])
def test_chair_methyl_blocks_one_axial_path_only_in_trans_isomer(tag, expected):
    rows = _approach(f"Br[C@H]1[C{tag}H](C)CCCC1")["measurements"]
    assert {r["leaving_position"] for r in rows} == {"axial", "equatorial"}
    assert {r["beta"] for r in rows if r["aligned"]} == expected
    for row in rows:
        if row["aligned"]:
            assert row["hydrogen_position"] == row["leaving_position"] == "axial"
            assert abs(row["torsion_deg"]) >= 160


def test_staggered_bromoethane_and_no_beta_h():
    result = _approach("CCBr", "acyclic", 4)
    assert result == _approach("CCBr", "acyclic", 4)
    for i in result["relative_kcal_mol"]:
        rows = [r for r in result["measurements"] if r["id"] == i]
        assert sum(r["aligned"] for r in rows) == 1
        assert sorted(abs(r["torsion_deg"]) for r in rows) == pytest.approx([60, 60, 180], abs=2)
    blocked = _approach("CC(C)(C)CBr", "acyclic", 4)
    assert all(r["hydrogen"] is None and not r["aligned"] for r in blocked["measurements"])


def test_butanone_priority_and_probe_contact():
    small = _approach("CCC(C)=O", "carbonyl", 4, 0.8)
    large = _approach("CCC(C)=O", "carbonyl", 4, 1.8)
    assert small["priority_atoms"] == [4, 1, 3]
    assert {r["face"] for r in small["measurements"]} == {"Re", "Si"}
    for a, b in zip(small["measurements"], large["measurements"]):
        assert a["angle_deg"] == 107
        assert a["clearance_A"] - b["clearance_A"] == pytest.approx(1)
        assert a["contacts"] < b["contacts"]


@pytest.mark.parametrize("tag, polar, chelate", [("@", "Si", "Re"), ("@@", "Re", "Si")])
def test_polar_and_chelated_poses_mirror(tag, polar, chelate):
    smiles = f"CO[C{tag}H](C)C=O"
    result = _approach(smiles, "compare", 8)
    assert result["measurements"] == _approach(smiles, "carbonyl", 8)["measurements"]
    p, q = [r for r in result["models"] if r["matches_model"]]
    assert p["face"] == polar and q["face"] == chelate
    assert abs(p["torsion_deg"]) == 90 and q["torsion_deg"] == 0
    assert p["OR_offset_deg"] > 150 and p["oxygen_gap_A"] > q["oxygen_gap_A"]
    assert q["alkyl_offset_deg"] > 120


@pytest.mark.parametrize("smiles, mode, message", [
    ("CC(OC)C=O", "compare", "stereochemistry"),
    ("CCC[C@H](C)C=O", "compare", "Compare models only"),
    ("CC(C)=O", "carbonyl", "distinguishable"),
    ("BrC1CCCCC1", "acyclic", "beta carbon"),
    ("CCBr.CCBr", "chair", "one substrate"),
])
def test_unsupported_inputs(smiles, mode, message):
    with pytest.raises(ValueError, match=message):
        _approach(smiles, mode, 2)


def test_editable_view_and_transfers():
    w = pytest.importorskip("ipywidgets")
    from organic_chemistry_toolkit._approach_view import _approach_view

    results, sent = [], []
    shared = dict(result_callback=results.append, structure_picker=lambda field: w.VBox([field]),
                  send_to=lambda s, dest: sent.append((s, dest)))
    view = _approach_view(w, shared, lambda cls, name, **kw: cls(description=name, **kw),
                          lambda name, *_: w.Button(description=name), lambda *items: w.HBox(items))
    _, examples, mode, substrate, picker, settings, actions, output = view.children
    select, load = examples.children
    run, send = actions.children
    select.index = 4
    load.click()
    settings.children[0].value = 4
    run.click()
    assert results[-1]["mode"] == "compare" and "chelation" in output.value
    picker.children[0].value = "CCBr"
    assert not output.value
    mode.value = "acyclic"
    send.click()
    run.click()
    assert sent == [("CCBr", "Workspace")]
    assert results[-1]["smiles"] == "CCBr" and "Aligned beta carbons: [0]" in output.value
