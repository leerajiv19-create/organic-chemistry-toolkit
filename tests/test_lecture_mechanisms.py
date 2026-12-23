"""Check both the printable structural stories and the interactive course paths."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._course_examples import _course_lessons
from organic_chemistry_toolkit._lecture_structures import _frames
from organic_chemistry_toolkit._lecture_view import (
    _chapters, _flow, _illustrated_path, _lectures, _lecture_view,
)


def _badge_pixels(png, color):
    from io import BytesIO
    import numpy as np
    from PIL import Image

    pixels = np.asarray(Image.open(BytesIO(png)).convert("RGB"), dtype=int)
    return (abs(pixels - color) < 12).all(axis=2)


def test_malonic_ester_carbanion_has_a_visible_minus_only_in_second_cell():
    from organic_chemistry_toolkit._lecture_structures import _lecture_grid

    molecules = [Chem.MolFromSmiles(s) for s in _frames["CHMB42"]["10"]["35–41"].split()]
    from organic_chemistry_toolkit._lecture_arrows import _labels
    grid = _lecture_grid(molecules, _labels["CHMB42"]["10"]["35–41"].split(";"))
    negative = _badge_pixels(grid, (5, 74, 161))
    height, width = negative.shape
    cell = negative[:height//2, width//3:2*width//3]
    assert cell.sum() == negative.sum() > 200
    y, x = cell.nonzero()
    assert x.max() - x.min() >= 18 and y.max() - y.min() >= 18
    # The white horizontal stroke must be visible even at notebook scale.
    mid_x, mid_y = (x.min()+x.max())//2, (y.min()+y.max())//2
    assert not cell[mid_y, mid_x-5:mid_x+6].any()
    assert cell[mid_y-5, mid_x] and cell[mid_y+5, mid_x]


def test_arrow_replay_shows_both_charge_signs_even_when_net_charge_is_zero():
    from organic_chemistry_toolkit._answer_key import _arrow_panel

    step = _flow(("C=CC", "HBr"))["steps"].iloc[0]
    before = _arrow_panel(step, full=True)
    after = _arrow_panel(step, full=True, after=True)
    for color in ((5, 74, 161), (164, 20, 68)):
        assert _badge_pixels(before, color).sum() < 30
        assert _badge_pixels(after, color).sum() > 300


@pytest.mark.parametrize("course,units", [("CHMB41", _chapters), ("CHMB42", _lectures)])
def test_every_lesson_has_a_drawable_sequence(course, units):
    from organic_chemistry_toolkit._lecture_arrows import _conditions, _labels, _overall

    for unit, rows in units.items():
        assert len(set(row[1] for row in rows)) == len(rows)
        for pages, name, stages, *inputs in rows:
            assert "|" in stages, name
            if not inputs:
                branches = _frames[course][unit][pages].split("|")
                transitions = _labels[course][unit][pages].split("|")
                conditions = _overall[course][unit][pages].split("|")
                for branch, arrows, label in zip(branches, transitions, conditions, strict=True):
                    assert label and all(arrows.split(";")), name
                    assert len(arrows.split(";")) == max(1, len(branch.split()) - 1), name
                    for smiles in branch.split():
                        assert Chem.MolFromSmiles(smiles) is not None, name
                continue
            assert _conditions(inputs).strip(), name
            report = _flow(inputs)
            selected = _illustrated_path(report, course, unit, pages)
            steps = report["steps"]
            assert selected in steps.path.values and steps.verified.all(), name
            assert steps.independent_electrons.eq("pass").all(), name
            for _, path in steps.groupby("path"):
                assert path.before.tolist()[1:] == path.after.tolist()[:-1], name
                assert all(path.drawing_arrows), name


def test_reagent_and_arrow_are_drawn_inside_reaction_png():
    from organic_chemistry_toolkit._lecture_structures import _reaction_images

    w = pytest.importorskip("ipywidgets")
    image, = _reaction_images(w, "CHMB42", "10", "35–41")
    ink = _badge_pixels(bytes(image.value), (24, 57, 82))
    height, width = ink.shape
    # All three reagent lines above a continuous shaft, within the inter-molecule gap.
    center = ink[:, width//2-128:width//2+128]
    assert all(center[y:y+20].any() for y in (30, 56, 82))
    assert center[height//2-10:height//2].sum(axis=1).max() > 230


def test_course_path_changes_replace_the_whole_story(tmp_path, monkeypatch):
    w = pytest.importorskip("ipywidgets")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("organic_chemistry_toolkit._lecture_view._lecture_file", lambda *_: None)
    course = "CHMB41"
    topic = w.Dropdown(options=list(_course_lessons[course]))
    view = _lecture_view(w, course, topic)
    example, _, page, source, tabs = view.children
    reaction, lesson = tabs.children
    assert [tabs.get_title(i) for i in (0, 1)] == ["Reaction", "Full mechanism"]
    assert page.description == "View lecture page"
    topic.value = "9 · Substitution and elimination"
    example.value = "Ch. 9 · E1: loss of a β proton"
    initial = bytes(reaction.children[0].value)
    assert initial.startswith(b"\x89PNG") and not lesson.children
    tabs.selected_index = 1
    player, story = lesson.children[-2:]
    assert "All 2 arrow steps" in story.children[0].value
    assert "Deprotonation forms the alkene" in story.children[3].value
    assert bytes(story.children[-1].value).startswith(b"\x89PNG")
    player.children[0].children[0].value = 1
    assert bytes(reaction.children[0].value) != initial
    tabs.selected_index = 0
    tabs.selected_index = 1
    assert lesson.children[-2] is player
    assert "All 3 arrow steps" in story.children[0].value
    assert "Water capture" in story.children[3].value
    page.click()
    assert "original PDF" in source.children[0].value
    topic.value = "2 · Acids and bases"
    assert not lesson.children and not source.children and tabs.selected_index == 0
    tabs.selected_index = 1
    assert bytes(lesson.children[-1].children[1].value).startswith(b"\x89PNG")


@pytest.mark.parametrize("course,example,cited", [
    ("CHMB41", "Ch. 6 · 1,2-Hydride shift", 13),
    ("CHMB42", "L. 10 · Robinson annulation", 21),
])
def test_choose_lecture_pdf_without_course_folder(course, example, cited, monkeypatch):
    from datetime import datetime, timezone
    from io import BytesIO
    from PIL import Image

    w = pytest.importorskip("ipywidgets")
    pytest.importorskip("pypdfium2")
    monkeypatch.setattr("organic_chemistry_toolkit._lecture_view._lecture_file", lambda *_: None)
    view = _lecture_view(w, course, w.Dropdown(options=list(_course_lessons[course])))
    choose, _, view_page, source, _ = view.children
    choose.value = example
    view_page.click()
    message, controls, image = source.children
    page, upload, close = controls.children
    assert "Choose PDF" in message.value and page.value == cited
    data = BytesIO()
    slide = Image.new("RGB", (80, 50), "white")
    slide.save(data, format="PDF", save_all=True, append_images=[slide] * (cited - 1))
    upload.value = (dict(name="My slides.pdf", content=data.getbuffer(), type="application/pdf",
                         size=data.tell(), last_modified=datetime.now(timezone.utc)),)
    assert bytes(image.value).startswith(b"\x89PNG") and "My slides.pdf" in message.value
    page.value = cited + 1
    assert not image.value and "Choose a PDF page" in message.value
    page.value = 1
    assert image.value and "PDF page 1" in message.value
    close.click()
    assert not source.children
    view_page.click()
    assert source.children[2].value and source.children[1].children[0].value == cited
    choose.value = choose.options[0]
    view_page.click()
    assert not source.children[2].value and "Choose PDF" in source.children[0].value


def test_fumarase_example_is_l_malate_and_reduction_is_trans():
    frames = _frames["CHMB41"]
    malate = Chem.MolFromSmiles(frames["6"]["47–48"].split()[-1])
    assert [cip for _, cip in Chem.FindMolChiralCenters(malate)] == ["S"]
    metals = [Chem.MolFromSmiles(s) for s in frames["7"]["32–33"].split()]
    assert [sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()) for m in metals] == [0, 1, 1, 0, 0]
    assert metals[-1].GetBondWithIdx(1).GetStereo() == Chem.BondStereo.STEREOE


def test_ring_hydride_preview_follows_selected_lecture_path():
    from organic_chemistry_toolkit._arrow_editor import _ledger_mol

    w = pytest.importorskip("ipywidgets")
    view = _lecture_view(w, "CHMB41", w.Dropdown(options=list(_course_lessons["CHMB41"])))
    choose, _, _, _, tabs = view.children
    choose.value = "Ch. 6 · 1,2-Hydride shift"
    reaction, lesson = tabs.children
    _, caption, preview = reaction.children
    assert "ring H(10)" in caption.value
    frames = [bytes(image.value) for image in preview.children]
    assert all(_badge_pixels(png, (255, 219, 102)).sum() > 100 for png in frames)
    tabs.selected_index = 1
    player = lesson.children[-2]
    paths = player.children[0].children[0]
    player.children[1].children[2].click()
    assert [bytes(image.value) for image in player.children[3].children] == frames
    report = _flow(("C=CC1CCCCC1", "HBr"))
    shift, = report["steps"].query("path == @paths.value and step == 2").itertuples()
    assert shift.drawing_arrows[0][:2] == ((2, 10), 1)
    for text, bound, positive in ((shift.mapped_before, 2, 1), (shift.mapped_after, 1, 2)):
        mol = _ledger_mol(text)
        assert mol.GetAtomWithIdx(2).IsInRing() and not mol.GetAtomWithIdx(1).IsInRing()
        assert mol.GetAtomWithIdx(10).GetAtomicNum() == 1
        assert mol.GetBondBetweenAtoms(bound, 10) and not mol.GetBondBetweenAtoms(positive, 10)
        assert mol.GetAtomWithIdx(positive).GetFormalCharge() == 1
    paths.value = 1
    assert len(reaction.children) == 1
    active = lesson.children[0].value.split("<details>")[0]
    assert "alternative path 1" in active and "Bromide captures" in active
    assert "Move the adjacent ring" not in active
    paths.value = 2
    assert "Move the adjacent ring" in lesson.children[0].value
    assert "ring H(10)" in reaction.children[1].value


def test_rearrangement_lesson_rejects_direct_capture_only():
    report = _flow(("C=CC1CCCCC1", "HBr"))
    report["steps"] = report["steps"].query("path == 1")
    with pytest.raises(ValueError, match="no matching replay"):
        _illustrated_path(report, "CHMB41", "6", "13–14")


def test_gold_follows_the_e2_site_instead_of_highlighting_every_beta_carbon():
    from organic_chemistry_toolkit._reaction_focus import _MARK, _net_focus

    report = _flow(("CC(Br)CC", "NaOEt"))
    seen = set()
    for number, path in report["steps"].groupby("path"):
        candidate = report["candidates"].iloc[number-1]
        if candidate.mechanism != "E2":
            continue
        source = Chem.MolFromSmiles("CC(Br)CC")
        product = Chem.MolFromSmiles(candidate.products[0])
        _net_focus((source, product), path)
        seen.add(tuple(a.GetIdx() for a in source.GetAtoms() if a.HasProp(_MARK)))
        bond, = [b for b in product.GetBonds() if b.HasProp(_MARK)]
        assert bond.GetBondType() == Chem.BondType.DOUBLE
    assert seen == {(0, 1, 2), (1, 2, 3)}


def test_ester_grignard_workup_highlights_new_bonds_and_excludes_unchanged_rings():
    from organic_chemistry_toolkit._lecture_arrows import _conditions, _shown_products
    from organic_chemistry_toolkit._reaction_focus import _MARK, _net_focus

    inputs = ("CC(=O)OC", "Grignard", "", "Br[Mg]c1ccccc1")
    report = _flow(inputs)
    assert _conditions(inputs) == "1. 2 equiv PhMgBr\n2. H₃O⁺"
    products = _shown_products(inputs, report, 1)
    assert "CO" in products
    # Reverse the fragment order and change SMILES traversal on purpose.
    product = Chem.MolFromSmiles("OC.c1ccccc1C(C)(O)c1ccccc1")
    source = Chem.MolFromSmiles("COC(C)=O")
    _net_focus((source, product), report["steps"])
    bonds = [b for b in product.GetBonds() if b.HasProp(_MARK)]
    assert len(bonds) == 3
    assert not any(b.IsInRing() for b in bonds)
    assert sum(b.GetBeginAtom().GetIsAromatic() or b.GetEndAtom().GetIsAromatic()
               for b in bonds) == 2


def test_illustrated_focus_is_present_on_every_structure_and_selects_real_bonds():
    from organic_chemistry_toolkit._lecture_focus import _annotate, _sites
    from organic_chemistry_toolkit._reaction_focus import _MARK

    for course, units in _frames.items():
        for unit, examples in units.items():
            for pages, frames in examples.items():
                branches = _sites(course, unit, pages)
                for branch, labels in zip(frames.split("|"), branches, strict=True):
                    for smiles, sites in zip(branch.split(), labels, strict=True):
                        mol = Chem.MolFromSmiles(smiles)
                        original = Chem.MolToSmiles(mol)
                        _annotate(mol, sites)
                        assert any(a.HasProp(_MARK) for a in mol.GetAtoms())
                        assert Chem.MolToSmiles(mol) == original


@pytest.mark.parametrize("chapter,prefix,products", [
    ("6", "2-Methylpropene", ("BrCC(Br)(C)C", "BrCC(O)(C)C")),
    ("6", "1-Butene", ("CC(O)CC", "CCCCO")),
    ("7", "1-Pentyne", ("CC(=O)CCC", "CCCCC=O")),
    ("9", "2-Bromobutane", ("CC[C@@H](C)C#N", "CC[C@@H](C)N=[N+]=[N-]")),
    ("9", "2-Bromo-2-methylbutane", ("CC=C(C)C", "C=C(C)CC")),
])
def test_comparison_opens_on_the_product_being_taught(chapter, prefix, products):
    pair = [row for row in _chapters[chapter] if row[1].startswith(prefix + " · ")]
    assert len(pair) == 2 and pair[0][3] == pair[1][3]
    for (pages, _, _, *inputs), product in zip(pair, products):
        report = _flow(inputs)
        path = _illustrated_path(report, "CHMB41", chapter, pages)
        assert Chem.CanonSmiles(product) in report["candidates"].iloc[path - 1].products


def test_directing_labels_match_brominated_products_not_ranking():
    from organic_chemistry_toolkit._lecture_view import _directing_sites

    lessons = [row for row in _lectures["2"] if row[4:5] == ("Br2/FeBr3",)]
    assert len(lessons) >= 10
    for _, name, _, substrate, reagent in lessons:
        candidates = _flow((substrate, reagent))["candidates"]
        labels = _directing_sites(substrate, candidates)
        # Independently measure distances in each final product, not the replay site map.
        for number, (product,) in enumerate(candidates.products, 1):
            mol = Chem.MolFromSmiles(product)
            br = next(a for a in mol.GetAtoms() if a.GetSymbol() == "Br")
            others = [a for a in mol.GetAtoms() if not a.GetIsAromatic() and a.GetSymbol() != "Br"
                      and any(n.GetIsAromatic() for n in a.GetNeighbors())]
            others.sort(key=lambda a: a.GetSymbol() != "O")
            directions = [{3: "ortho", 4: "meta", 5: "para"}[
                len(Chem.GetShortestPath(mol, br.GetIdx(), a.GetIdx())) - 1] for a in others]
            assert labels[number] == ", ".join(f"{d} to C{c}" for d, c in zip(directions, (1, 4))), name


def test_directing_replay_updates_charge_positions():
    w = pytest.importorskip("ipywidgets")
    view = _lecture_view(w, "CHMB42", w.Dropdown(options=list(_course_lessons["CHMB42"])))
    choose, _, _, _, tabs = view.children
    lesson = tabs.children[1]
    choose.value = "L. 2 · Directors agree · 4-nitroanisole"
    tabs.selected_index = 1
    player, overview = lesson.children[-2:]
    paths = player.children[0].children[0]
    for label, number in paths.options:
        paths.value = number
        text = overview.children[1].value
        assert label.split(" · ")[1] in text
        assert ("C1, C3 and C5" if "ortho to C1" in label else "C2, C4 and C6") in text
