"""Optional standalone render. First run verify_sn2.py with the toolkit."""
import json
from pathlib import Path

import numpy as np
from manim import (
    AnimationGroup, Circle, Create, CurvedArrow, DashedLine, Dot, FadeIn, FadeOut, Line,
    Polygon, RoundedRectangle, Scene, Text, Transform, ValueTracker, VGroup,
    always_redraw, linear, smooth,
)

INK, SUB, MINT, GOLD, BLUE = "#F5F8FF", "#AFC3D8", "#55E2BF", "#FFC479", "#68B7FF"


def _text(label, size, color=INK):
    return Text(label, font="Segoe UI", font_size=size, color=color)


def _minus():
    return VGroup(Circle(radius=.17, color=BLUE, stroke_width=3),
                  Line([-.095, 0, 0], [.095, 0, 0], color=BLUE, stroke_width=3))


class BacksideAttack(Scene):
    def construct(self):
        ledger = json.loads(Path(__file__).with_name("sn2.json").read_text("utf8"))
        assert ledger["transfers"] == [[5, [5, 1]], [[1, 2], 2]]
        self.camera.background_color = "#0C1B2C"
        t = ValueTracker(0)
        def point(i):
            start, end = (np.array(ledger[k][str(i)]) for k in ("start", "finish"))
            x, y, z = start + t.get_value() * (end - start)
            return np.array([x + .43*z, .83*y + .21*z, 0])

        self.add(_text("SN2   /   Backside attack", 34).move_to([0, 3.35, 0]),
                 _text("2-bromobutane   +   cyanide     •     DMSO", 20, SUB).move_to([0, 2.72, 0]),
                 _text("Schematic motion    /    One concerted step    /    Sodium ion omitted", 16, SUB)
                 .move_to([0, -3.53, 0]))
        def caption(s):
            return VGroup(RoundedRectangle(width=12.7, height=.82, corner_radius=.17,
                          fill_color="#16344A", fill_opacity=1, stroke_opacity=0),
                          _text(s, 23)).move_to([0, -2.77, 0])
        note = caption("The carbon end of cyanide approaches opposite bromine.")
        self.add(note)

        def diagram():
            a = t.get_value()
            center = point(2)
            methyl = point(1)
            ethyl = point(4) + np.array([0, -.44, 0])
            hydrogen = np.array([2*a-1 + .69, -1.02, 0])
            body = VGroup()
            def link(p, q, color=INK, thickness=4):
                body.add(Line(p, q, buff=.29, stroke_width=thickness, color=color))
            link(center, methyl)
            # Hashed wedge behind the page, filled wedge toward the viewer.
            for k in range(1, 8):
                p = ethyl*(.11 + k*.095)
                dx = np.array([.024*k, 0, 0])
                body.add(Line(p-dx, p+dx, stroke_width=3, color=INK))
            base = hydrogen*.76
            body.add(Polygon(.24*hydrogen, base+[-.15, 0, 0], base+[.15, 0, 0],
                             fill_color=INK, fill_opacity=1, stroke_width=0))
            for i, fraction, color in ((6, a, MINT), (3, 1-a, GOLD)):
                if fraction > .01:
                    bond = Line(center, point(i), buff=.32, stroke_width=5, color=color)
                    if fraction < .99:
                        bond = DashedLine(bond.get_start(), bond.get_end(), dash_length=.14,
                                          stroke_width=5, color=color).set_opacity(fraction**.55)
                    body.add(bond)
            for dy in (-.09, 0, .09):
                link(point(7)+[0, dy, 0], point(6)+[0, dy, 0], MINT, 3)
            for label, pos, color in (("C", center, INK), ("CH₃", methyl, INK),
                                      ("CH₂CH₃", ethyl, INK), ("H", hydrogen, INK),
                                      ("N", point(7), MINT), ("C", point(6), MINT),
                                      ("Br", point(3), GOLD)):
                body.add(_text(label, 28, color).move_to(pos))
            if a < .01:
                body.add(_minus().move_to(point(6)+[.32, .45, 0]))
                for dy in (-.08, .08):
                    body.add(Dot(point(6)+[.29, dy, 0], radius=.035, color=MINT))
            elif a > .99:
                body.add(_minus().move_to(point(3)+[.43, .42, 0]))
            else:
                for i in (3, 6):
                    body.add(_text("δ−", 21, BLUE).move_to(point(i)+[0, .5, 0]))
            return body

        drawing = always_redraw(diagram)
        self.add(drawing)
        self.wait(2)
        arrows = VGroup(CurvedArrow(point(6)+[.29, .13, 0], [-.27, .23, 0],
                                    angle=-1.15, color=MINT, tip_length=.21),
                        CurvedArrow([1, .05, 0], point(3)+[0, .35, 0],
                                    angle=-2, color=GOLD, tip_length=.18))
        self.play(Transform(note, caption("One pair forms C–C as the C–Br pair moves to bromine.")),
                  AnimationGroup(*(Create(x) for x in arrows)), run_time=1.5)
        self.wait(2)
        self.play(FadeOut(arrows), run_time=.35)
        self.play(t.animate.set_value(1), run_time=3.6, rate_func=smooth)
        self.play(Transform(note, caption("The three retained groups invert. Bromide leaves with the bond pair.")))
        self.play(FadeIn(_text("2-methylbutanenitrile   +   bromide", 19, MINT).move_to([0, -2.12, 0])))
        self.wait(2.5)
