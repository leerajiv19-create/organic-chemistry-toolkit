"""Independent checkpoints for the worked lecture ledgers."""

from collections import Counter

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._lecture_view import _chapters, _flow, _lectures
from organic_chemistry_toolkit._lecture_replay import _worked, _comparisons


def _comparison(course, unit, pages):
    units = _chapters if course == "CHMB41" else _lectures
    inputs, = [r[3:] for r in units[unit] if r[0] == pages and r[3:] in _comparisons]
    return _flow(inputs)


def _steps(unit, pages, course=_lectures):
    lesson, = (row for row in course[unit] if row[0] == pages and row[3:] in _worked)
    return _flow(lesson[3:])["steps"]


@pytest.mark.parametrize("inputs", list(_worked))
def test_worked_steps_preserve_individual_atoms_charge_and_arrow_ends(inputs):
    steps = _flow(inputs)["steps"]
    assert steps.verified.all() and steps.independent_electrons.eq("pass").all()
    assert steps.mapped_before.tolist()[1:] == steps.mapped_after.tolist()[:-1]
    for step in steps.itertuples():
        left, right = map(_ledger_mol, (step.mapped_before, step.mapped_after))
        assert Chem.GetFormalCharge(left) == Chem.GetFormalCharge(right)
        for a, b in zip(left.GetAtoms(), right.GetAtoms(), strict=True):
            assert (a.GetAtomicNum(), a.GetIsotope()) == (b.GetAtomicNum(), b.GetIsotope())
        for (s, t), (tail, head, _) in zip(step.transfers, step.drawing_arrows, strict=True):
            assert s == tail
            if step.electrons_per_arrow == 1:
                assert head == t
            elif isinstance(t, tuple) and not left.GetBondBetweenAtoms(*t):
                assert set(t).difference(s if isinstance(s, tuple) else (s,)) == {head}
            else:
                assert head == t


def test_reject_wrong_site_even_when_formula_matches():
    from organic_chemistry_toolkit._lecture_replay import _replay, _geminal

    with pytest.raises(ValueError, match="lacks predicted fragment"):
        _replay("wrong regioisomer", "CC#C", "CC(Br)CBr", "Br.Br", _geminal)


def _parts(state):
    return Counter(Chem.CanonSmiles(s) for s in state.split("."))


def test_bromination_passes_through_trans_dibromoalkene():
    steps = _steps("7", "20", _chapters)
    assert _parts(steps.iloc[1].after) == _parts("C/C(Br)=C(Br)/C.BrBr")
    assert _parts(steps.iloc[1].after) != _parts(r"C/C(Br)=C(Br)\C.BrBr")
    assert _parts(steps.iloc[-1].after) == _parts("CC(Br)(Br)C(Br)(Br)C")


def test_external_chloride_inverts_only_at_carbon_displacement():
    steps = _steps("10", "13", _chapters)
    assert Chem.CanonSmiles("C[C@H](OS(=O)Cl)CC") in _parts(steps.iloc[1].after)
    assert Chem.CanonSmiles("C[C@@H](Cl)CC") in _parts(steps.iloc[2].after)
    assert Chem.CanonSmiles("C[C@H](Cl)CC") not in _parts(steps.iloc[-1].after)


def test_epoxide_water_attacks_tertiary_end_not_terminal_end():
    step = _steps("10", "50–52", _chapters).iloc[1]
    before, after = map(_ledger_mol, (step.mapped_before, step.mapped_after))
    tertiary, = [a.GetIdx() for a in before.GetAtoms() if a.GetAtomicNum() == 6
                 and sum(n.GetAtomicNum() == 6 for n in a.GetNeighbors()) == 3]
    oxygens = {n.GetIdx() for n in before.GetAtomWithIdx(tertiary).GetNeighbors() if n.GetAtomicNum() == 8}
    new = {n.GetIdx() for n in after.GetAtomWithIdx(tertiary).GetNeighbors() if n.GetAtomicNum() == 8}
    assert len(oxygens) == len(new) == 1 and oxygens.isdisjoint(new)


def test_deuterium_moves_once_to_the_ethanol_oxygen():
    steps = _steps("5", "42")
    assert _parts(steps.iloc[0].after) == _parts("CC[OH+][2H].O")
    assert _parts(steps.iloc[-1].after) == _parts("CCO[2H].[OH3+]")


def test_malonate_hydrolyzes_twice_before_decarboxylation():
    states = [_parts(s) for s in _steps("10", "35–41").after]
    salt = Chem.CanonSmiles("CC(C(=O)[O-])C(=O)[O-]")
    acid = Chem.CanonSmiles("CC(C(=O)O)C(=O)O")
    positions = [next(i for i, state in enumerate(states) if key in state)
                 for key in (salt, acid, "O=C=O", "CCC(=O)O")]
    assert all(a < b for a, b in zip(positions, positions[1:]))
    assert states[-1] == _parts("CCC(=O)O.O=C=O.CCO.CCO.CCO.O.O.[Br-].[OH3+]")


def test_robinson_michael_adduct_precedes_ring_closure_and_dehydration():
    states = [_parts(s) for s in _steps("10", "21–28").after]
    assert "CC(=O)CCC1CCCCC1=O" in states[2]
    assert Chem.CanonSmiles("O=C1CCC2CCCCC2(O)C1") in states[5]
    assert states[-1] == _parts("O=C1CCC2CCCCC2=C1.O.[OH-]")


def test_diazotization_releases_nitrogen_before_pyridone_tautomerization():
    states = [_parts(s) for s in _steps("11", "70").after]
    assert Chem.CanonSmiles("N#[N+]c1ccccn1") in states[8]
    assert "N#N" in states[9] and "Oc1ccccn1" in states[10]
    assert Chem.CanonSmiles("O=c1cccc[nH]1") in states[-1]


@pytest.mark.parametrize("key,expected", [
    (("CHMB41", "9", "118–120"), ("C=CC(O)CC", "OCC=CCC", "C=CC=CC.C[OH2+]")),
    (("CHMB41", "10", "46–47"), ("CI.CCCO", "CI.CCI.O")),
    (("CHMB42", "7–8", "49"), ("C=[N+]1CCCC1", "CN1[C@H](C)[C@@H](C)N(C)C1")),
    (("CHMB42", "7–8", "74–79"), ("C=CC(O)(C)C", "CCCC(C)=O")),
    (("CHMB42", "7–8", "80"), ("BrCCC(=O)OC", "CC=CC(=O)[O-].CO")),
    (("CHMB42", "9", "17"), ("C=CO", "C=CO")),
    (("CHMB42", "9", "23–25"), ("O=C1C(Br)(Br)CCCC1", "CC(=O)[O-].BrC(Br)Br")),
])
def test_comparisons_have_distinct_sources_and_complete_independent_ledgers(key, expected):
    from xml.etree.ElementTree import fromstring
    from organic_chemistry_toolkit._mechanism_cdxml import _cdxml
    from organic_chemistry_toolkit._lecture_arrows import _shown_products
    from organic_chemistry_toolkit._reaction_focus import _MARK, _net_focus

    report = _comparison(*key)
    assert len(report["branch_inputs"]) == len(report["candidates"]) == len(expected)
    assert set(report["steps"].path) == set(range(1, len(expected)+1))
    for i, target in enumerate(expected, 1):
        inputs = report["branch_inputs"][i]
        steps = report["steps"].query("path == @i")
        assert list(steps.step) == list(range(1, len(steps)+1))
        products = ".".join(_shown_products(inputs, report, i))
        assert _parts(products) == _parts(target)
        assert not _parts(target) - _parts(steps.iloc[-1].after)
        assert not _parts(inputs[0]) - _parts(steps.iloc[0].before)
        mols = [Chem.MolFromSmiles(s) for s in (inputs[0], products)]
        _net_focus(mols, steps)
        assert all(any(a.HasProp(_MARK) for a in m.GetAtoms()) for m in mols)
        assert fromstring(_cdxml(report, i)).tag == "CDXML"


def test_enol_routes_regenerate_different_catalysts():
    report = _comparison("CHMB42", "9", "17")
    acid, base = (g for _, g in report["steps"].groupby("path"))
    assert _parts(acid.iloc[0].after) == _parts("CC=[OH+].O")
    assert _parts(base.iloc[0].after) == _parts("C=C[O-].O")
    assert _parts(acid.iloc[-1].after) == _parts("C=CO.[OH3+]")
    assert _parts(base.iloc[-1].after) == _parts("C=CO.[OH-]")


def test_bromoform_path_consumes_three_bromines_and_four_hydroxides():
    steps = _comparison("CHMB42", "9", "23–25")["steps"].query("path == 2")
    assert _parts(steps.iloc[0].before) == _parts("CC(C)=O.BrBr.BrBr.BrBr.[OH-].[OH-].[OH-].[OH-]")
    assert "CC(=O)C(Br)(Br)Br" in _parts(steps.iloc[5].after)
    assert _parts(steps.iloc[-1].after) == _parts("CC(=O)[O-].BrC(Br)Br.O.O.O.[Br-].[Br-].[Br-]")


def test_aminal_closure_preserves_both_local_arrangements():
    def arrangement(mol, index):
        # Ring closure may reorder neighbors in SMILES. Normalize the local
        # tag by permutation parity, not the CIP ranks of the product.
        atom = mol.GetAtomWithIdx(index)
        ids = [n.GetIdx() for n in atom.GetNeighbors()]
        swaps = sum(x > y for i, x in enumerate(ids) for y in ids[i+1:])
        tag = atom.GetChiralTag()
        assert tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        return sorted(ids), (swaps + (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW)) % 2

    steps = _comparison("CHMB42", "7–8", "49")["steps"].query("path == 2")
    before = _ledger_mol(steps.iloc[0].mapped_before)
    for text in steps.mapped_after:
        state = _ledger_mol(text)
        for index in (2, 4):
            assert arrangement(state, index) == arrangement(before, index)


def test_nbs_propagation_uses_two_fishhooks_per_new_bond():
    inputs, = [row[3:] for row in _lectures["11"] if row[0] == "68–69"]
    assert inputs == ("CCc1ccccn1", "NBS, heat") and inputs not in _worked
    steps = _flow(inputs)["steps"]
    assert len(steps) == 2 and steps.electrons_per_arrow.eq(1).all()
    for step in steps.itertuples():
        assert step.transfers == [(s, t) for s, t, _ in step.drawing_arrows]
        sinks = [t for _, t in step.transfers if isinstance(t, tuple)]
        assert len(sinks) == 2 and sinks[0] == sinks[1]
        assert not _ledger_mol(step.mapped_before).GetBondBetweenAtoms(*sinks[0])
        after = _ledger_mol(step.mapped_after)
        assert after.GetBondBetweenAtoms(*sinks[0])
        assert sum(a.GetNumRadicalElectrons() for a in after.GetAtoms()) == 1
    assert _parts(steps.iloc[-1].after) == _parts("CC(Br)c1ccccn1.Br.[Br]")


def test_ether_drawing_recovers_from_degenerate_layout(monkeypatch):
    from io import BytesIO
    import numpy as np
    from PIL import Image
    from organic_chemistry_toolkit import _reaction_focus
    from organic_chemistry_toolkit._answer_key import _arrow_panel

    step = _comparison("CHMB41", "10", "46–47")["steps"].iloc[1]
    draw = _reaction_focus._draw
    attempts = []

    def draw_frame(drawer, mol):
        attempts.append((drawer, Chem.MolToSmiles(mol)))
        if len(attempts) == 1:
            raise RuntimeError("Cannot normalize a zero length vector")
        draw(drawer, mol)

    monkeypatch.setattr(_reaction_focus, "_draw", draw_frame)
    with Image.open(BytesIO(_arrow_panel(step, full=True))) as image:
        pixels = np.asarray(image.convert("RGB"), dtype=np.int16)
        for color in ((5, 74, 161), (164, 20, 68), (255, 219, 102)):
            assert np.all(abs(pixels - color) < 6, axis=2).sum() > 30
    first, second = attempts
    assert first[0] is not second[0] and first[1] == second[1]


def test_comparison_choice_resets_reaction_player_and_export():
    w = pytest.importorskip("ipywidgets")
    from organic_chemistry_toolkit._course_examples import _course_lessons
    from organic_chemistry_toolkit._lecture_view import _lecture_view

    topic = w.Dropdown(options=list(_course_lessons["CHMB41"]))
    choose, info, _, _, tabs = _lecture_view(w, "CHMB41", topic).children
    choose.value = "Ch. 10 · Ether cleavage by SN2"
    assert "Arrow playback" in info.value
    reaction, lesson = tabs.children
    first = bytes(reaction.children[0].value)
    tabs.selected_index = 1
    player, overview = lesson.children[-2:]
    assert isinstance(player, w.VBox), getattr(overview, "value", "Missing playback controls")
    path, export, link = player.children[0].children
    slider = player.children[1].children[-1]
    slider.value = 2
    export.click()
    assert "mechanism-path-1.cdxml" in link.value
    path.value = 2
    assert not link.value and slider.value == 1 and slider.max == 4
    assert "CCOC · excess HI" in overview.children[0].value
    assert "Methyl ethyl ether" in lesson.children[0].value
    assert bytes(reaction.children[0].value) != first
    path.value = 1
    assert bytes(reaction.children[0].value) == first
