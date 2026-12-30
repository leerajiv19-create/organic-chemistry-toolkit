import ipywidgets as w
import pytest

from organic_chemistry_toolkit._reaction_view import _reaction_view


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _walk(child)


@pytest.fixture
def view():
    reports, saved, sent, pickers = [], [], [], []

    def picker(field):
        pickers.append(field)
        return w.Label(field.description)

    panel = _reaction_view(
        w,
        {"structure_picker": picker, "result_callback": reports.append},
        saved.append,
        lambda smiles, name: sent.append((smiles, name)),
    )
    fields = {item.description: item for item in _walk(panel) if getattr(item, "description", "")}
    assert pickers == [fields["Substrate"], fields["Partner"]]
    return fields, reports, saved, sent, panel


def _html(panel):
    return " ".join(item.value for item in _walk(panel) if isinstance(item, w.HTML))


def test_major_only_preserves_both_internal_geometries(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "NaOEt"
    fields["Substrate"].value = "CC(Br)CC"
    fields["Solvent"].value = ""
    fields["Temp (°C)"].value = "80"
    fields["Compare stereochemistry"].value = True
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    assert reports[-1]["favored"] is None
    assert {value[1] for _, value in fields["Product"].options} == {"C/C=C/C", "C/C=C\\C"}
    for index in range(2):
        fields["Product"].index = index
        assert "No E/Z preference assigned" in _html(panel)


def test_exchange_selection_shows_which_identical_donor_acted(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "alkoxide or thiolate"
    fields["Substrate"].value = "CCBr"
    fields["Partner"].value = "CC[O-]"
    fields["Solvent"].value = "ethanol"
    fields["Predict reaction"].click()
    assert reports[-1]["status"] == "unranked"
    ethers = [(label, value) for label, value in fields["Product"].options if value[1] == "CCOCC"]
    assert len(ethers) == 2
    for label, value in ethers:
        fields["Product"].value = value
        source = "solvent" if "after exchange" in label else "supplied alkoxide"
        assert f"Active oxygen:</b> {source} O[2]" in _html(panel)
        assert f"from {source} C[" in _html(panel)


def test_elimination_only_answer_does_not_hide_capture(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "HOAc"
    fields["Substrate"].value = "CC(C)C(C)(Br)CC"
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    report = reports[-1]
    assert report["major_answer"] == []
    assert len(report["displayed_groups"]) == 4
    assert "Preferred within elimination only" in _html(panel)
    assert "CCC(C)=C(C)C" in _html(panel)


def test_checked_path_tracks_selected_product(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "NaCCH"
    fields["Load example"].click()
    fields["Solvent"].value = "dry THF"
    fields["Predict reaction"].click()
    assert "Full mixture and pair transfers" in _html(panel)
    for label, value in fields["Product"].options:
        fields["Product"].value = value
        assert ("3D approach:" in _html(panel)) == ("E2" in label)
        assert reports[-1]["discovered_paths"][value[0]]["moves"] in _html(panel)
    fields["Reagent"].value = "acyl chloride + nucleophile"
    fields["Load example"].click()
    fields["Predict reaction"].click()
    assert "carbonyl reformation" in _html(panel)
    assert "3D approach:" not in _html(panel)


@pytest.mark.parametrize("substrate,key,solvent,partner,n", [
    ("CC1CO1", "HBr", "", "", 2),
    ("CC1CO1", "H2O/H+", "water", "", 3),
    ("CC1CO1", "NaOEt", "EtOH", "", 2),
    ("CC(C)=O", "secondary amine/H+", "", "CNC", 6),
])
def test_opening_and_condensation_replay_selected_path(view, substrate, key, solvent, partner, n):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = key
    fields["Substrate"].value = substrate
    fields["Partner"].value = partner
    fields["Solvent"].value = solvent
    fields["Predict reaction"].click()
    assert not fields["Explain selected path"].disabled
    fields["Product"].value = fields["Product"].options[-1][1]
    fields["Explain selected path"].click()
    assert len(reports[-1]["steps"]) == n
    assert set(reports[-1]["steps"].path) == {fields["Product"].value[0]}
    assert "Independent electron count: pass" in _html(panel)


def test_ester_aminolysis_replay_from_partner_fields(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "acyl chloride + nucleophile"
    fields["Substrate"].value = "CCC(=O)OC"
    fields["Partner"].value = "Nc1ccccc1"
    fields["Predict reaction"].click()
    assert reports[-1]["candidates"].products.tolist() == [("CCC(=O)Nc1ccccc1",)]
    fields["Explain selected path"].click()
    assert "Independent electron count: pass" in _html(panel)
    assert len(reports[-1]["steps"]) == 3


def test_practice_runs_live_and_clears_on_edit(view):
    fields, reports, _, _, panel = view
    practice = fields["Practice question"]
    for label, index in practice.options[1:]:
        before = len(reports)
        practice.value = index
        assert len(reports) == before and "Reference ·" not in _html(panel)
        fields["Predict reaction"].click()
        assert len(reports) == before + 1, label
        assert "Displayed products match the reference." in _html(panel), label
        assert reports[-1]["reagent"] == fields["Reagent"].value
    practice.value = next(i for label, i in practice.options if "Clayden 22.10" in label)
    fields["Substrate"].value = "CC=O"
    fields["Predict reaction"].click()
    assert practice.label == "Custom reaction" and "Reference ·" not in _html(panel)
    assert reports[-1]["candidates"].products.tolist() == [("CCO",)]


def test_practice_rejects_missing_mirror(view, monkeypatch):
    from organic_chemistry_toolkit import _reaction_view as reactions
    fields, reports, _, _, panel = view
    practice = fields["Practice question"]
    practice.value = next(i for label, i in practice.options if "Fall 2016 2b" in label)
    solver = reactions.predict_reaction

    def incomplete(**args):
        report = solver(**args)
        report["candidates"] = report["candidates"].iloc[:1]
        return report

    monkeypatch.setattr(reactions, "predict_reaction", incomplete)
    fields["Predict reaction"].click()
    assert len(reports[-1]["candidates"]) == 1
    assert "do not include the full reference" in _html(panel)
    fields["Load example"].click()
    assert practice.label == "Custom reaction" and "Reference ·" not in _html(panel)


def test_product_formula_review_and_reuse(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "Br2"
    fields["Substrate"].value = "C=CCCCO"
    fields["Product formula"].value = "C5H9OBr"
    fields["Predict reaction"].click()
    assert len(reports[-1]["candidates"]) == 2
    assert "Excluded paths" in _html(panel) and "net atom and charge changes match" in _html(panel)
    fields["Use as substrate"].click()
    assert fields["Product formula"].value == ""


def test_product_configurations_follow_selected_deuterated_face(view):
    fields, _, _, _, panel = view
    fields["Reagent"].value = "BD3"
    fields["Substrate"].value = "CC1=CCCCC1"
    fields["Product formula"].value = "C7H13DO"
    fields["Predict reaction"].click()
    assignments = set()
    for index in (0, 1):
        fields["Product"].index = index
        assignments.add(_html(panel).split("Product configurations:</b> ")[1].split(".")[0])
    assert assignments == {"C[1]: S, C[7]: S", "C[1]: R, C[7]: R"}


def test_major_request_keeps_full_ledger_and_abstains_on_ties(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "HCl (kinetic)"
    fields["Substrate"].value = "CC1=CCCC=C1"
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    assert len(fields["Product"].options) == len(reports[-1]["major_answer"]) == 2
    assert len(reports[-1]["candidates"]) > 2
    fields["Reagent"].value = "HCl (cold)"
    fields["Predict reaction"].click()
    assert not reports[-1]["major_answer"]
    assert "Major product unresolved" in _html(panel)
    assert len(reports[-1]["displayed_groups"]) == 6
    assert len(reports[-1]["candidates"]) == 8


def test_minor_product_is_visible_and_replayable(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "HBr"
    fields["Substrate"].value = "CC1=CCCCC1"
    fields["Major product requested"].value = False
    fields["Predict reaction"].click()
    minor, = [value for label, value in fields["Product"].options if "Predicted minor" in label]
    fields["Product"].value = minor
    assert "secondary cation" in _html(panel)
    fields["Explain selected path"].click()
    assert set(reports[-1]["steps"].path) == {minor[0]}
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    assert "Predicted minor:" in _html(panel) and minor[1] in _html(panel)
    assert reports[-1]["major_answer"] == [("CC1(Br)CCCCC1",)]


def test_unranked_does_not_imply_equal_pathway_support(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "HCl"
    fields["Substrate"].value = "C=CC(C)C"
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    assert reports[-1]["major_answer"] == []
    assert len(fields["Product"].options) == 3
    label, value = next(item for item in fields["Product"].options if item[1][1] == "CC(C)CCCl")
    assert "Unfavorable" in label
    fields["Product"].value = value
    assert "Path assessment: mechanistically unfavorable" in _html(panel)
    assert "primary site" in _html(panel)


def test_selected_ether_replay_uses_edited_partner(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *a, **kw: None)
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "alkoxide/OTs"
    fields["Load example"].click()
    fields["Partner"].value = "C[O-]"
    fields["Predict reaction"].click()
    assert reports[-1]["candidates"].products.tolist() == [("CCOC",)]
    fields["Explain selected path"].click()
    assert "Arrow replay unavailable" not in _html(panel)
    step, = reports[-1]["steps"].itertuples()
    assert step.verified and "CCOC" in step.after.split(".")


def test_major_request_distinguishes_one_candidate_from_a_preference(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "Mg then water"
    fields["Substrate"].value = "Cc1ccc(Br)cc1"
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    assert "One candidate group" in _html(panel)
    assert reports[-1]["major_answer"] == []
    assert reports[-1]["displayed_groups"] == [("Cc1ccccc1",)]
    fields["Reagent"].value = "HBr/ROOR"
    fields["Substrate"].value = "CC1=CCCCC1"
    fields["Predict reaction"].click()
    assert "Same connectivity, 4 stereochemical possibilities" in _html(panel)
    assert not reports[-1]["major_answer"]


def test_saponification_displays_all_equivalents(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "NaOH"
    fields["Substrate"].value = "CCCC(=O)OCCOC(=O)CCC"
    fields["Solvent"].value = "water"
    fields["Predict reaction"].click()
    assert reports[-1]["status"] == "unranked"
    assert "CCCC(=O)[O-] + CCCC(=O)[O-] + OCCO + [Na+] + [Na+]" in _html(panel)
    fields["Explain selected path"].click()
    steps = reports[-1]["steps"]
    assert len(steps) == 6 and steps.independent_electrons.eq("pass").all()
    assert steps.iloc[-1].after.count("[Na+]") == 2
    assert "One hydroxide is consumed per ester" in _html(panel)


def test_ordered_workup_does_not_offer_insertion_arrows(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *args, **kwargs: None)
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "Mg then water"
    fields["Substrate"].value = "Cc1ccc(Br)cc1"
    fields["Solvent"].value = "ether"
    fields["Predict reaction"].click()
    steps = _html(panel).split("Ordered steps")[-1]
    assert steps.index("Grignard formation") < steps.index("aryl Grignard protonation")
    assert "[Mg]" in steps and reports[-1]["candidates"].iloc[0].products == ("Cc1ccccc1",)
    fields["Explain selected path"].click()
    assert reports[-1]["status"] == "partial"
    assert len(reports[-1]["steps"]) == 1
    assert "Workup only" in _html(panel)


def test_competition_and_arrows(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow

    fields, reports, _, _, panel = view
    drawings = []
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *a, **kw: drawings.append(a))
    fields["Predict reaction"].click()
    assert reports[-1]["status"] == "unranked"
    assert {item.mechanism for item in reports[-1]["candidates"].itertuples()} == {"SN2", "E2"}
    assert sum(bool(item.value) for item in _walk(panel) if isinstance(item, w.Image)) == 2
    fields["Product"].index = 1
    assert "Unranked geometries" in _html(panel)
    fields["Show mechanisms"].click()
    assert drawings
    assert set(reports[-1]["steps"].path) == {1, 2, 3}
    assert reports[-1]["steps"].verified.all()
    assert "Path 2, step 1" in _html(panel)


def test_hbr_geometry_display_and_minor_path_replay(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow
    fields, reports, _, _, panel = view
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *a, **kw: None)
    fields["Reagent"].value = "HBr"
    fields["Substrate"].value = "CC#CCCC"
    compare, = [item for item in _walk(panel)
                if getattr(item, "description", "") == "Compare stereochemistry"]
    assert compare.layout.display != "none"
    compare.value = True
    fields["Major product requested"].value = True
    fields["Predict reaction"].click()
    assert len(fields["Product"].options) == len(reports[-1]["major_answer"]) == 2
    fields["Major product requested"].value = False
    fields["Predict reaction"].click()
    assert len(fields["Product"].options) == 4
    fields["Product"].index = 3
    assert "same side" in _html(panel)
    fields["Explain selected path"].click()
    assert reports[-1]["steps"].path.tolist() == [4, 4]


def test_selected_diene_replay_is_cleared_on_change(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow
    fields, reports, _, _, panel = view
    drawings = []
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *a, **kw: drawings.append(a))
    fields["Reagent"].value = "HCl (kinetic)"
    fields["Substrate"].value = "CC1=CCCC=C1"
    fields["Predict reaction"].click()
    fields["Product"].index = 4
    fields["Explain selected path"].click()
    assert len(drawings) == 3
    assert reports[-1]["status"] == "ranked"
    assert reports[-1]["steps"].path.tolist() == [5, 5]
    assert len(reports[-1]["candidates"]) == 8
    assert "Path 5, step 2" in _html(panel) and "1,4 addition" in _html(panel)
    fields["Product"].index = 1
    assert "Path 5, step 2" not in _html(panel)


def test_reuse_exact_selected_stereoisomer(view):
    fields, reports, saved, sent, panel = view
    fields["Reagent"].value = "NaBH4"
    fields["Substrate"].value = "CCC(C)=O"
    # The checkbox label follows the current reagent, not the initial dropdown.
    faces, = [item for item in _walk(panel) if getattr(item, "description", "") == "Compare ketone faces"]
    faces.value = True
    fields["Solvent"].value = "MeOH"
    fields["Temp (°C)"].value = "0"
    fields["Predict reaction"].click()
    candidates = reports[-1]["candidates"]
    assert set(candidates.hydride_face) == {"Re", "Si"}
    second = candidates.iloc[1].products[0]
    assert "@" in second
    fields["Product"].index = 1
    fields["Save to library"].click()
    assert saved == [second]
    for destination in ("Spectroscopy", "Workspace", "3D"):
        fields[destination].click()
        assert sent[-1] == (second, destination)
    fields["Use as substrate"].click()
    assert fields["Substrate"].value == second
    assert fields["Solvent"].value == fields["Temp (°C)"].value == ""
    assert fields["Product"].value is None


def test_partner_and_blocked_medium(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *args, **kwargs: None)
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "Grignard"
    fields["Load example"].click()
    assert fields["Partner"].value == "C[Mg]Br"
    fields["Predict reaction"].click()
    assert fields["Product"].value[1] == "CC(C)O"
    assert not fields["Show mechanisms"].disabled
    assert "Partner C[0]" in _html(panel)
    fields["Explain selected path"].click()
    assert len(reports[-1]["steps"]) == 2
    assert "later workup" in _html(panel)
    fields["Solvent"].value = "water"
    assert fields["Product"].value is None
    fields["Predict reaction"].click()
    assert reports[-1]["status"] == "no prediction"
    assert "Incompatible reaction medium" in _html(panel)


def test_invalid_input_stays_offline(view, monkeypatch):
    from organic_chemistry_toolkit import core

    monkeypatch.setattr(core, "_require_module", lambda *args: pytest.fail("Network lookup attempted"))
    fields, reports, _, _, panel = view
    fields["Substrate"].value = "ethanol"
    fields["Predict reaction"].click()
    assert "valid substrate SMILES" in _html(panel)
    assert not reports
