"""Ordered enolate paths share their checked drawings with the browser player."""

from copy import deepcopy
import os

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, _route_view
from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._scheme_graph import _from_route, _solve


@pytest.fixture(scope="module")
def prepared():
    salt = "CC[O-].[Na+]"
    return plan_retrosynthesis(
        "COC(C)=C(C)C(C)=O", [salt, "CI", "CC(=O)CC(C)=O", salt, "CI"],
        via="CC(=O)C(C)C(C)=O", final_reaction="ketone enolate O-alkylation",
        max_steps=2, max_nodes=30, carbon_stock=True, show=False,
    )


def _freeform(prepared):
    board = _from_route(prepared["steps"].to_dict("records"))
    _, path = _solve(board)["answers"][0]
    return [dict(inputs=(s.substrate, s.partner), reaction=s.template, settings=s.settings,
                 forward_product=s.product, conditions=s.reagent) for s in path]


def test_checked_drawings_keep_zero_based_sites_and_transferred_h(prepared, monkeypatch):
    from organic_chemistry_toolkit import _answer_key

    draw = _answer_key._arrow_panel
    rows = []

    def record(row, **kwargs):
        if not kwargs.get("after"):
            rows.append(row)
        return draw(row, **kwargs)

    monkeypatch.setattr(_answer_key, "_arrow_panel", record)
    carbon, oxygen = prepared["steps"].to_dict("records")
    html = _route_view._replay(carbon)
    assert html.count("<iframe") == 1 and "capture at C[3]" in html
    assert [(r.path, r.step) for r in rows] == [(1, 1), (1, 2)]
    activation, capture = rows
    assert activation.transfers == ((9, (9, 11)), ((3, 11), 3))
    assert capture.transfers == ((3, (3, 13)), ((13, 14), 14))
    before, intermediate, added, after = map(_ledger_mol, (
        activation.mapped_before, activation.mapped_after, capture.mapped_before, capture.mapped_after))
    for mol, parent in zip((before, intermediate, added, after), (3, 9, 9, 9)):
        assert mol.GetAtomWithIdx(11).GetSymbol() == "H"
        assert mol.GetBondBetweenAtoms(parent, 11)
    assert added.GetNumAtoms() == intermediate.GetNumAtoms() + 2
    assert added.GetBondBetweenAtoms(13, 14) and not after.GetBondBetweenAtoms(13, 14)
    assert after.GetBondBetweenAtoms(3, 13)
    assert carbon["forward_product"] in Chem.MolToSmiles(Chem.RemoveHs(after)).split(".")
    rows.clear()
    html = _route_view._replay(oxygen)
    assert html.count("<iframe") == 2 and html.count("data:image/png") == 4
    assert [(r.path, r.step) for r in rows] == [(2, 1), (2, 2), (3, 1), (3, 2)]
    for row in rows[1::2]:
        assert f"Path {row.path} · alpha C[{row.alpha}] · capture at O[{row.site}]" in html
        assert len(row.drawing_arrows) == 3
        product = _ledger_mol(row.mapped_after)
        assert product.GetBondBetweenAtoms(row.site, row.transfers[1][1][1])
        assert oxygen["forward_product"] in Chem.MolToSmiles(Chem.RemoveHs(product)).split(".")


def test_stale_stage_or_freeform_condition_has_no_player(prepared):
    step = deepcopy(prepared["steps"].to_dict("records")[0])
    step["enolate_paths"][0]["steps"][0]["after"] = step["enolate_paths"][0]["steps"][1]["after"]
    carbon, oxygen = _freeform(prepared)
    for stale in (step, dict(carbon, conditions="reversed"), dict(oxygen, forward_product="CCO"),
                  dict(oxygen, settings=dict(oxygen["settings"], solvent="water"))):
        html = _route_view._replay(stale)
        assert "No arrow replay" in html and "<iframe" not in html


def test_compare_steps_clear_previous_playback(prepared):
    import ipywidgets as w

    view = _route_view._route_view(w, prepared, lambda _: None)
    panel = view.children[-1].children[0]
    pick = next(c for c in panel.children if getattr(c, "description", "") == "Step")
    replay = next(c for c in panel.children if getattr(c, "description", "") == "Replay arrows")
    replay.click()
    assert view._report_html().count("<iframe") == 2
    pick.value = 1
    assert "<iframe" not in view._report_html()
    replay.click()
    assert view._report_html().count("<iframe") == 1


@pytest.mark.skipif(not os.getenv("OCTK_PLAYBACK_BROWSER"), reason="requires local Playwright Chromium")
def test_browser_transfer_and_stage_reset(prepared):
    from playwright.sync_api import sync_playwright, expect

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=os.getenv("OCTK_CHROMIUM"))
        page = browser.new_page()
        for step, count in zip(_freeform(prepared), (1, 2)):
            page.evaluate("html => { document.body.innerHTML = html; }", _route_view._replay(step))
            expect(page.locator("iframe")).to_have_count(count)
            frame = page.locator("iframe").last.content_frame
            slider = frame.get_by_label("Transfer position")
            expect(slider).to_be_enabled()
            canvas = frame.locator("canvas")
            pixels = "() => document.querySelector('canvas').toDataURL()"
            before = canvas.evaluate(pixels)
            frame.get_by_text("Play transfer", exact=True).click()
            frame.get_by_text("Pause transfer", exact=True).click()
            slider.fill("600")
            arrows = canvas.evaluate(pixels)
            slider.fill("1000")
            expect(frame.get_by_text("After transfer", exact=True)).to_be_visible()
            assert len({before, arrows, canvas.evaluate(pixels)}) == 3
            frame.locator("nav button").last.click()
            expect(slider).to_be_enabled()
            expect(slider).to_have_value("0")
            assert "atom 14" in canvas.get_attribute("aria-label")
            slider.fill("1000")
            expect(frame.get_by_text("After transfer", exact=True)).to_be_visible()
        browser.close()
