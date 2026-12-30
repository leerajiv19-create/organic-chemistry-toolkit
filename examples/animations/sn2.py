"""Manim Community scene. Run verify_sn2.py first with the toolkit."""
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from manim import (
    Arrow, Circle, Create, CurvedArrow, DashedLine, Dot, FadeIn, FadeOut,
    Line, Polygon, RoundedRectangle, Scene, Text, ValueTracker, VGroup,
    always_redraw, linear, smooth,
)

INK, SUB, MINT, GOLD, BLUE = "#F3F7FF", "#ADC2D6", "#52E6C4", "#FFBA68", "#76BEFF"
BG, RULE, VIOLET = "#091625", "#294158", "#C1ABFF"


def xy(x, y):
    return np.array([x, y, 0.])


@lru_cache(None)
def glyph(label, size, color, bold):
    return Text(label, font="Segoe UI", font_size=size, color=color,
                weight="BOLD" if bold else "NORMAL")


def text(label, size, x, y, color=INK, bold=False):
    return glyph(label, size, color, bold).copy().move_to(xy(x, y))


def minus(p):
    return VGroup(Circle(radius=.16, color=BLUE, stroke_width=3),
                  Line(xy(-.09, 0), xy(.09, 0), color=BLUE, stroke_width=3)).move_to(p)


def molecule(coords, progress, *, organic_only=False):
    """Project the verified poses; depth separates the two wedge bonds."""
    a = progress
    def point(i):
        start, end = (coords[k][str(i)] for k in ("start", "finish"))
        return (1-a)*start + a*end

    center, bromine, cyano, nitrogen = map(point, (2, 3, 6, 7))
    methyl = point(1) * xy(1, .86)
    ethyl = point(4)
    # The implicit H is on the viewer's side. Project the two depths in
    # opposite directions so both ligands remain readable at the midpoint.
    hydrogen = xy(ethyl[0] - .75*ethyl[2], -1.43)
    ethyl = xy(ethyl[0] + .75*ethyl[2], -1.43)
    group = VGroup()
    def atom(label, pos, color=INK, size=32):
        group.add(text(label, size, *pos[:2], color, True))

    group.add(Line(center, methyl, buff=.34, stroke_width=4.5, color=INK))
    for pos, solid in ((hydrogen, True), (ethyl, False)):
        unit = (pos-center)/np.linalg.norm(pos-center)
        normal = xy(-unit[1], unit[0])
        start, end = center + .32*unit, pos - (.38 if solid else .54)*unit
        if solid:
            group.add(Polygon(start, end+.16*normal, end-.16*normal,
                              fill_color=INK, fill_opacity=1, stroke_width=0))
        else:
            for f in np.linspace(0, 1, 8):
                mid = start + f*(end-start)
                offset = (.025+.15*f)*normal
                group.add(Line(mid-offset, mid+offset, stroke_width=3, color=INK))
    atom("CH₃", methyl)
    # Keep the first carbon of the condensed label at the bond endpoint.
    atom("CH₂CH₃", ethyl + xy(.51, 0), size=29)
    atom("H", hydrogen)
    atom("C", center, size=37)
    for pos, fraction, color in ((cyano, a, MINT), (bromine, 1-a, GOLD)):
        if fraction <= 0:
            continue
        bond = Line(center, pos, buff=.37, stroke_width=6, color=color)
        if fraction < 1:
            # Crossfade solids and dashes instead of blinking at the endpoints.
            solid = max(0, 2*fraction-1)
            group.add(DashedLine(bond.get_start(), bond.get_end(), dash_length=.15,
                                 stroke_width=6, color=color).set_opacity(1-abs(2*fraction-1)))
            bond.set_opacity(solid)
        group.add(bond)
    if not organic_only or a == 1:
        for dy in (-.105, 0, .105):
            group.add(Line(nitrogen+xy(0, dy), cyano+xy(0, dy), buff=.29,
                           color=MINT, stroke_width=3.5))
        atom("N", nitrogen, MINT)
        atom("C", cyano, MINT)
    if not organic_only or a == 0:
        atom("Br", bromine, GOLD)
    if not organic_only:
        if a == 0:
            group.add(minus(cyano+xy(-.32, .47)))
            for dy in (-.085, .085):
                group.add(Dot(cyano+xy(.32, dy), radius=.043, color=MINT))
        elif a == 1:
            group.add(minus(bromine+xy(.43, .39)))
        else:
            for pos in (cyano, bromine):
                group.add(text("δ−", 24, pos[0], .54, BLUE))
    return group


class BacksideAttack(Scene):
    def construct(self):
        data = json.loads(Path(__file__).with_name("sn2.json").read_text("utf8"))
        assert data["transfers"] == [[5, [5, 1]], [[1, 2], 2]]
        coords = {k: {i: np.array(p, dtype=float) for i, p in data[k].items()}
                  for k in ("start", "finish")}
        self.camera.background_color = BG
        progress = ValueTracker(0)
        diagram = always_redraw(lambda: molecule(coords, progress.get_value()))
        header = VGroup(
            text("S", 32, -6.18, 3.22, MINT, True),
            text("N", 21, -5.87, 3.08, MINT, True),
            text("2", 32, -5.55, 3.22, MINT, True),
            Line(xy(-5.04, 2.96), xy(-5.04, 3.48), color=RULE),
            text("Backside attack", 31, -2.95, 3.22, INK, True),
            text("2-bromobutane   +   cyanide     /     DMSO", 19, 3.7, 3.22, SUB),
            Line(xy(-6.42, 2.65), xy(6.42, 2.65), stroke_width=2, color=RULE),
            RoundedRectangle(width=12.9, height=1.36, corner_radius=.18,
                             fill_color="#12283D", fill_opacity=1, stroke_width=0).move_to(xy(0, -2.89)))
        self.add(header)
        def caption(number, title, body, color=MINT):
            group = VGroup(text(f"0{number}    /    {title}", 18, 0, -2.58, color, True),
                           text(body, 25, 0, -3.12))
            assert group.width < 12.65, body
            return group

        note = caption(1, "BACKSIDE APPROACH", "Which end of cyanide attacks, and from which side?")
        self.play(FadeIn(diagram), FadeIn(note), run_time=.65)
        self.wait(1.7)

        def update(next_note, *animations):
            nonlocal note
            self.play(FadeOut(note, shift=xy(0, -.06)), FadeIn(next_note, shift=xy(0, .06)),
                      *animations, run_time=.5)
            note = next_note

        axis = VGroup(Arrow(xy(-3.48, 0), xy(-.45, 0), buff=0, color=MINT,
                            stroke_width=4, tip_length=.21),
                      text("180°", 23, -2.2, .39, MINT, True))
        roles = VGroup(text("Nucleophile", 22, -4.75, -.78, MINT),
                       text("Leaving group", 22, 3.27, -.77, GOLD))
        update(caption(1, "BACKSIDE APPROACH", "Cyanide attacks through carbon, opposite the C–Br bond."),
               FadeIn(roles), FadeIn(axis))
        self.wait(2.6)
        update(caption(2, "ELECTRON FLOW", "A lone pair forms the C–C bond as the C–Br pair moves to Br."),
               FadeOut(axis), FadeOut(roles))
        arrows = VGroup(
            CurvedArrow(xy(-3.68, .14), xy(-.35, .2), angle=-1.32, color=MINT, tip_length=.22),
            CurvedArrow(xy(1, .03), xy(2.04, .35), angle=-2.55, color=GOLD, tip_length=.2))
        self.play(*(Create(arrow) for arrow in arrows), run_time=1.1)
        self.wait(2.8)
        update(caption(3, "ONE CONCERTED STEP", "Watch CH₃, CH₂CH₃ and H swing across the central carbon."),
               FadeOut(arrows))
        self.play(progress.animate.set_value(.5), rate_func=smooth, run_time=2.4)
        tags = VGroup(text("Forming", 21, -1.65, -.55, MINT),
                      text("Breaking", 21, 1.65, -.55, GOLD))
        update(caption(3, "TRANSITION STATE   ‡", "Both bonds are partial. There is no intermediate.", VIOLET),
               FadeIn(tags))
        self.wait(2.2)
        update(caption(3, "TRANSITION STATE   ‡", "The central carbon and its three retained groups lie in one plane.", VIOLET))
        self.wait(2.6)
        update(caption(3, "INVERSION", "Bromide takes the electron pair. The carbon’s configuration inverts.", GOLD),
               FadeOut(tags))
        self.play(progress.animate.set_value(1), rate_func=smooth, run_time=2.4)
        self.wait(1.9)
        diagram.clear_updaters()
        self.play(FadeOut(diagram), run_time=.35)
        comparison = VGroup()
        for x, a, label, color in ((-3.4, 0, "(S)-2-bromobutane", GOLD),
                                   (3.65, 1, "(R)-2-methylbutanenitrile", MINT)):
            pose = molecule(coords, a, organic_only=True)
            pose.scale(.78, about_point=xy(0, 0)).shift(xy(x, .38))
            comparison.add(pose, text(label, 23, x, -1.52, color, True))
        comparison.add(Arrow(xy(-.91, .38), xy(.17, .38), color=SUB, buff=0, tip_length=.2),
                       text("CN⁻", 18, -.37, .76, SUB))
        update(caption(4, "COMPARE THE STEREOCENTERS", "Follow CH₃: it leans left before substitution and right afterward."),
               FadeIn(comparison))
        self.wait(3.3)
        update(caption(4, "THE KEY IDEA", "Backside attack inverts the geometry. In this example, S becomes R."))
        self.wait(3)
