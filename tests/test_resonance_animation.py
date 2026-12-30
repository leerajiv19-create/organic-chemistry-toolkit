from io import BytesIO

import ipywidgets as w
import numpy as np
from PIL import Image

from organic_chemistry_toolkit import _reaction_focus
from organic_chemistry_toolkit._resonance_player import _explore


def test_formate_pairs_move_together_with_fixed_explicit_h(monkeypatch):
    positions = []
    draw = _reaction_focus._draw

    def record(drawer, mol):
        draw(drawer, mol)
        positions.append([(a.GetSymbol(), tuple(drawer.GetDrawCoords(a.GetIdx())))
                          for a in mol.GetAtoms()])

    monkeypatch.setattr(_reaction_focus, "_draw", record)
    header, _, pictures, _ = _explore(w, "[H:1][C:2](=[O:3])[O-:4]").children
    assert positions[0] == positions[1]
    assert positions[0][0][0] == "H"
    left, _, right = pictures.children
    header.children[1].value = True
    player, = pictures.children
    play, slider = player.children[0].children
    movie = player.children[-1]
    assert bytes(movie.value) == bytes(left.value)

    def dots():
        rgb = np.asarray(Image.open(BytesIO(movie.value)))[:, :, :3]
        return np.all(rgb == [255, 206, 71], axis=2)

    play.value = 1
    start = dots()
    slider.value = 10
    middle = dots()
    assert play.value == 10
    # Two distinct clusters, one for each simultaneous pair, both in motion.
    for region in np.array_split(middle, 2):
        assert region.any()
    assert not (start & middle).any()
    play.value = play.max
    assert bytes(movie.value) == bytes(right.value) != bytes(left.value)
    assert len(positions) == 2
    header.children[1].value = False
    assert pictures.children[0] is left and pictures.children[2] is right


def test_change_pair_during_playback_resets_frame_and_caption():
    header, choices, pictures, caption = _explore(
        w, "[O-:1][N+:2](=[O:3])[O-:4]").children
    header.children[1].value = True
    player, = pictures.children
    play, slider = player.children[0].children
    play.playing = True
    play.value = 8
    previous = caption.value
    choices.index = 1
    assert not play.playing and slider.value == play.value == 0
    assert caption.value != previous
    assert "↔" in player.children[-2].value
    header.children[1].value = False
    assert bytes(player.children[-1].value) == bytes(pictures.children[0].value)


def test_no_animation_for_radical_or_unchecked_state():
    assert "closed-shell" in _explore(w, "[CH3:1]").value
    assert "No independently checked" in _explore(w, "[CH4:1]").value
