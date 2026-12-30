"""Offline lecture movies. Run from the checkout with the toolkit, skia-python and av."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import av
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
import skia as sk

from organic_chemistry_toolkit._arrow_editor import _ledger_mol
from organic_chemistry_toolkit._charge_marks import _badge_position, _charge_labels
from organic_chemistry_toolkit._lecture_arrows import _conditions, _labels, _overall, _shown_products
from organic_chemistry_toolkit._lecture_structures import _frames
from organic_chemistry_toolkit._lecture_view import _chapters, _lectures, _flow, _illustrated_path
from organic_chemistry_toolkit.mechanisms import _clear_arc


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "course-videos"
W, H, FPS = 1280, 720, 24
DW, DH = 1176, 438
BG, CARD, WHITE, SUB = 0xff091625, 0xff13283d, 0xfff2f7ff, 0xffa9c1d6
MINT, GOLD, BLUE, RED = 0xff51e8c0, 0xffffc367, 0xff72c2ff, 0xffff7b89
COLORS = (MINT, GOLD, 0xffc3a5ff, 0xffff91b5, BLUE)
CATALOG = {"CHMB41": _chapters, "CHMB42": _lectures}


def paint(color, width=0, alpha=1):
    p = sk.Paint(AntiAlias=True, Color=color)
    if width:
        p.setStyle(sk.Paint.kStroke_Style)
        p.setStrokeWidth(width)
        p.setStrokeCap(sk.Paint.kRound_Cap)
    p.setAlphaf(float(np.clip(alpha, 0, 1)))
    return p


@lru_cache(None)
def font(size, bold):
    style = sk.FontStyle.Bold() if bold else sk.FontStyle.Normal()
    return sk.Font(sk.Typeface.MakeFromName("Segoe UI", style), size)


def label(c, value, x, y, size, color=WHITE, *, bold=False, align="left", space=1200):
    value = "   /   ".join(value.splitlines())
    f = font(size, bold)
    width = f.measureText(value)
    if width > space:
        f = font(math.floor(size*space/width), bold)
        width = f.measureText(value)
    x -= width * {"left": 0, "center": .5, "right": 1}[align]
    c.drawString(value, x, y, f, paint(color))


def svg_path(data):
    """RDKit outlines letters as quadratic curves, including isotope labels."""
    p = sk.Path()
    for cmd, args in re.findall(r"([a-zA-Z])([^a-zA-Z]*)", data):
        xy = [float(s) for s in args.replace(",", " ").split()]
        {"M": p.moveTo, "L": p.lineTo, "Q": p.quadTo, "C": p.cubicTo, "Z": p.close}[cmd](*xy)
    p.setFillType(sk.PathFillType.kEvenOdd)
    return p


def edges(m):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in m.GetBonds()}


def compact(mol, protected):
    """Condense only spectator C–H bonds; preserve indexed H used anywhere on the path."""
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        i = a.GetIdx()
        if (a.GetAtomicNum() == 1 and i not in protected and not a.GetIsotope()
                and a.GetDegree() == 1 and a.GetNeighbors()[0].GetAtomicNum() == 6):
            continue
        a.SetAtomMapNum(i+1)
    params = Chem.RemoveHsParameters()
    params.removeMapped = False
    result = Chem.RemoveHs(m, params)
    indices = []
    for a in result.GetAtoms():
        indices.append(a.GetAtomMapNum()-1)
        a.SetAtomMapNum(0)
    assert min(indices) >= 0 and protected.issubset(indices)
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(Chem.RemoveHs(result))
    return result, indices


class Drawing:
    """Keep RDKit's exact wedge, isotope, radical and label shapes anchored to ledger atoms."""
    def __init__(self, mol, previous=None, indices=None, fixed=False, layout=None):
        self.mol = mol
        m = Chem.Mol(mol)
        Chem.Kekulize(m, clearAromaticFlags=True)
        if layout:
            conf = Chem.Conformer(m.GetNumAtoms())
            conf.Set3D(False)
            for i, original in enumerate(indices):
                conf.SetAtomPosition(i, (*layout[original], 0.))
            m.AddConformer(conf)
        elif fixed:
            m.AddConformer(previous.conf)
        else:
            rdDepictor.Compute2DCoords(m)
            # Crowded hypervalent centers can superimpose unrelated atoms.
            pts = m.GetConformer().GetPositions()
            ia, ib = np.triu_indices(len(pts), 1)
            if np.any(np.linalg.norm(pts[ia]-pts[ib], axis=1) < .40):
                from rdkit.Chem import rdCoordGen
                rdCoordGen.AddCoords(m)
        self.conf = m.GetConformer()
        if not fixed and not layout:
            x = self.conf.GetPositions()[:, :2]
            if np.ptp(x[:, 1]) > np.ptp(x[:, 0]):
                for i, (a, b) in enumerate(x):
                    self.conf.SetAtomPosition(i, (-b, a, 0.))
        if previous and not fixed and not layout:
            # Orient with the persistent skeleton. A reflection would flip a stereocenter.
            keep = sorted({i for e in edges(m) & edges(previous.mol) for i in e
                           if m.GetAtomWithIdx(i).GetAtomicNum() > 1})
            if len(keep) >= 2:
                x = self.conf.GetPositions()[:, :2]
                y = previous.conf.GetPositions()[keep, :2]
                cov = (x[keep]-x[keep].mean(0)).T @ (y-y.mean(0))
                u, _, v = np.linalg.svd(cov)
                rot = u @ np.diag([1., np.linalg.det(u @ v)]) @ v
                oriented = x @ rot
                if np.ptp(oriented[:, 0]) >= .9*np.ptp(oriented[:, 1]):
                    for i, (a, b) in enumerate(oriented):
                        self.conf.SetAtomPosition(i, (a, b, 0.))
        dr = rdMolDraw2D.MolDraw2DSVG(DW, DH)
        opts = dr.drawOptions()
        opts.padding = .105
        opts.bondLineWidth = 3.4
        opts.maxFontSize = 42
        opts.minFontSize = 17
        self.index = {}
        if indices is not None:
            for i, original in enumerate(indices):
                self.index[original] = i
                m.GetAtomWithIdx(i).SetProp("atomNote", str(original))
        opts.annotationFontScale = .49
        opts.fixedBondLength = 160
        _charge_labels(m, opts)
        # RDKit otherwise adds drawing-only chiral H atoms to some ring
        # junctions. Wedge existing bonds instead, keeping ledger indices.
        opts.prepareMolsBeforeDrawing = False
        prepared = rdMolDraw2D.PrepareMolForDrawing(m, kekulize=False, addChiralHs=False)
        assert prepared.GetNumAtoms() == m.GetNumAtoms()
        dr.DrawMolecule(prepared)
        dr.FinishDrawing()
        self.xy = np.array([[p.x, p.y] for p in (dr.GetDrawCoords(i) for i in range(m.GetNumAtoms()))])
        if fixed:
            # RDKit can recenter a new charge label. Reuse the original
            # camera transform for the entire resonance contributor.
            old = previous.xy
            scale = np.linalg.norm(old-old.mean(0))/np.linalg.norm(self.xy-self.xy.mean(0))
            shift = old.mean(0)-scale*self.xy.mean(0)
            self.xy = scale*self.xy+shift
            assert np.allclose(self.xy, old, atol=.01)
        self.parts = []
        for item in ET.fromstring(dr.GetDrawingText()):
            if item.tag.endswith("rect"):
                continue
            cls = item.get("class", "")
            ids = tuple(map(int, re.findall(r"atom-(\d+)", cls)))
            assert all(i < len(self.xy) for i in ids)
            style = item.get("style", "")
            color = item.get("fill") or re.search(r"(?:stroke|fill):(#\w+)", style)[1]
            color = {"#FF0000": RED, "#0000FF": BLUE, "#00CC00": MINT, "#7F4C19": GOLD,
                     "#FF7F00": GOLD, "#FFFF00": GOLD, "#33CCCC": MINT}.get(color, WHITE)
            width = opts.bondLineWidth if "fill:none" in style else 0
            if cls == "note":
                color = SUB
            path = svg_path(item.attrib["d"])
            if fixed:
                path.transform(sk.Matrix.MakeAll(scale, 0, shift[0], 0, scale, shift[1], 0, 0, 1))
            self.parts.append((path, ids, color, width))
        self.badges = []
        surface = sk.Surface(DW, DH)
        self.draw(surface.getCanvas(), self.xy, 1)
        self.ink = surface.toarray()[:, :, 3] > 0
        for atom in m.GetAtoms():
            q, i = atom.GetFormalCharge(), atom.GetIdx()
            if q:
                x, y, r = _badge_position(self.ink, self.xy, i, 14)
                self.ink[y-r:y+r+1, x-r:x+r+1] = True
                self.badges.append((i, int(x), int(y), r, q))

    def draw(self, c, points, opacity):
        if opacity <= 0:
            return
        moving = points is not self.xy
        transforms = {}
        pens = {}
        for path, ids, color, width in self.parts:
            if moving and not ids:
                continue
            if (color, width) not in pens:
                pens[color, width] = paint(color, width, opacity)
            if moving:
                if ids not in transforms:
                    i = ids[0]
                    matrix = sk.Matrix.Translate(*points[i])
                    if len(ids) == 2:
                        j = ids[1]
                        u, v = self.xy[j]-self.xy[i], points[j]-points[i]
                        scale = np.linalg.norm(v)/max(.01, np.linalg.norm(u))
                        matrix.preRotate(math.degrees(math.atan2(*v[::-1])-math.atan2(*u[::-1])))
                        matrix.preScale(scale, scale)
                    matrix.preTranslate(*-self.xy[i])
                    transforms[ids] = matrix
                c.save()
                c.concat(transforms[ids])
            c.drawPath(path, pens[color, width])
            if moving:
                c.restore()
        for i, x, y, r, q in self.badges:
            x, y = points[i]-self.xy[i]+[x, y]
            color = 0xff0671cb if q < 0 else 0xffcb3052
            c.drawCircle(x, y, r, paint(color, alpha=opacity))
            sign = ("+" if q > 0 else "−")
            s = (str(abs(q)) if abs(q) > 1 else "") + sign
            f = font(round(r * (1.1 if abs(q) > 1 else 1.55)), True)
            c.drawString(s, x-f.measureText(s)/2, y+r*.48, f, paint(WHITE, alpha=opacity))


def arrows(drawing, step):
    def pos(site):
        ids = site if isinstance(site, tuple) else (site,)
        return drawing.xy[[drawing.index[i] for i in ids]].mean(0)
    result, used = [], {}
    for source, sink, bend in step.drawing_arrows:
        a, b = pos(source), pos(sink)
        diff = b-a
        distance = np.linalg.norm(diff)
        if distance < 1:
            raise ValueError(f"Coincident arrow endpoints: {step.action}")
        curv = _clear_arc(a, b, bend, drawing.ink)
        if (source, sink) in used:
            curv = -used[source, sink]
        used[source, sink] = curv
        guide = (a+b)/2 + curv*np.array([-diff[1], diff[0]])
        guide = np.clip(guide, [12, 12], [DW-12, DH-12])
        def trim(p, site):
            length = 4 if isinstance(site, tuple) else 16
            return p+(guide-p)*min(.32, length/max(1, np.linalg.norm(guide-p)))
        result.append((trim(a, source), guide, trim(b, sink)))
    return result


def curve(c, coords, color, single, t):
    a, g, b = coords
    control = a+t*(g-a)
    tip = (1-t)*control + t*((1-t)*g+t*b)
    tangent = tip-control
    tangent /= max(.01, np.linalg.norm(tangent))
    normal = np.array([-tangent[1], tangent[0]])
    path = sk.Path().moveTo(*a).quadTo(*control, *tip)
    length = min(14, np.linalg.norm(tip-a)*.38)
    for side in ([1] if single else [1, -1]):
        path.moveTo(*tip).lineTo(*(tip-length*tangent+side*length*.54*normal))
    c.drawPath(path, paint(BG, 8))
    c.drawPath(path, paint(color, 4))


def motion(start, end):
    """Bend crossing tracks apart in screen space, never move either endpoint.

    A fragment can be placed on opposite sides of the substrate by two
    independent depictions. Deflect tracks sideways rather than interpolating
    straight through other labels. Spread each correction over several frames.
    """
    t = np.arange(26, dtype=float)/25
    ease = (t*t*(3-2*t))[:, None, None]
    line = (1-ease)*start.xy + ease*end.xy
    i, j = np.triu_indices(len(start.xy), 1)
    if not len(i) or np.allclose(start.xy, end.xy):
        return line
    initial = line[:, i]-line[:, j]
    distance = np.linalg.norm(initial, axis=2)
    clearance = np.minimum(42, .85*np.minimum(distance[0], distance[-1]))
    if np.all(distance >= np.minimum(clearance, 22)):
        return line
    # Route an isolated spectator around the outside of the skeleton, not
    # through its center. Its paths use the same coordinates at both ends.
    for atom in start.mol.GetAtoms():
        k = atom.GetIdx()
        if atom.GetDegree() or end.mol.GetAtomWithIdx(k).GetDegree():
            continue
        if not np.any(distance[:, (i == k) | (j == k)] < 32):
            continue
        others = np.delete(line, k, axis=1)
        routes = []
        for x in (max(58, others[:, :, 0].min()-75), min(DW-58, others[:, :, 0].max()+75)):
            route = line[:, k].copy()
            route[:, 0] += (x-route[:, 0])*np.sin(t*np.pi)**2
            gap = np.linalg.norm(route[:, None]-others, axis=2).min()
            routes.append((min(gap, 65)-abs(x-route[0, 0])*.02, route))
        line[:, k] = max(routes, key=lambda r: r[0])[1]
    # Choose the passing side once per pair. A head-on collision needs
    # a normal even when the two projected centers coincide exactly.
    velocity = initial[-1]-initial[0]
    normal = np.column_stack((-velocity[:, 1], velocity[:, 0]))
    normal /= np.maximum(.001, np.linalg.norm(normal, axis=1, keepdims=True))
    normal[(initial[0]*normal).sum(1) < 0] *= -1
    weights = np.exp(-((t[:, None]-t[None, :])/.14)**2)
    weights *= (4*t*(1-t))[:, None]
    frozen = {tuple(sorted(e)) for e in edges(start.mol) & edges(end.mol)}
    linked = np.array([(a, b) in frozen for a, b in zip(i, j)])
    points = line.copy()
    for _ in range(16):
        delta = points[:, i]-points[:, j]
        dist = np.linalg.norm(delta, axis=2)
        gaps = clearance-dist
        bad = np.flatnonzero(gaps.max(0) > 1)
        if not len(bad):
            break
        offset = np.zeros_like(line)
        for k in bad:
            peak = gaps[:, k].argmax()
            direction = delta[peak, k]/max(.001, dist[peak, k])
            if dist[peak, k] < 8 or direction @ normal[k] < .2:
                direction = normal[k]
            # Avoid collapsing a rotating, persistent bond at its midpoint.
            amount = min(15., gaps[peak, k] * (.48 if linked[k] else .38))
            push = weights[:, peak, None]*amount*direction
            offset[:, i[k]] += push
            offset[:, j[k]] -= push
        points[1:-1] = np.clip(points[1:-1]+offset[1:-1], [26, 26], [DW-26, DH-26])
    return points


def frames(info, start, end, step, number):
    """Hold each state for reading; only moving intervals need 24 distinct frames/s."""
    mapped = step is not None
    positions = motion(start, end) if mapped else None
    tracks = arrows(start, step) if mapped else []
    single = mapped and step.electrons_per_arrow == 1
    active = set()
    if mapped:
        for pair in step.transfers:
            for site in pair:
                active.update(start.index[i] for i in (site if isinstance(site, tuple) else [site]))
    pixels = np.empty((H, W, 4), np.uint8)
    surface = sk.Surface.MakeRasterDirect(sk.ImageInfo.MakeN32Premul(W, H), pixels)
    c = surface.getCanvas()
    c.clear(BG)
    label(c, info["location"].upper(), 52, 44, 21, MINT, bold=True)
    label(c, info["title"], 52, 89, 33, bold=True, space=760)
    label(c, info["branch"], W-52, 44, 20, SUB, align="right", space=450)
    label(c, info["conditions"], W-52, 87, 23, GOLD, align="right", space=395)
    c.drawRoundRect(sk.Rect.MakeXYWH(42, 111, W-84, 442), 22, 22, paint(CARD))
    total = len(info["actions"])
    caption = info["actions"][number]
    if font(22, True).measureText(caption) > W-104:
        words = caption.split()
        split = min(range(1, len(words)), key=lambda i: abs(len(" ".join(words[:i]))-len(caption)/2))
        label(c, " ".join(words[:split]), 52, 638, 24, bold=True, space=W-104)
        label(c, " ".join(words[split:]), 52, 669, 24, bold=True, space=W-104)
    else:
        label(c, caption, 52, 659, 29, bold=True, space=W-104)
    label(c, f"{number+1:02}   /   {total:02}", W-52, 602, 22, SUB, align="right", bold=True)
    for i in range(total):
        span = (W-104)/total
        c.drawLine(52+i*span, 694, 52+(i+1)*span-7, 694, paint(MINT if i <= number else 0xff30445b, 5))
    base = surface.makeImageSnapshot()
    def render(phase, t, status, frame_index=0):
        c.drawImage(base, 0, 0)
        label(c, status, 52, 602, 21, MINT if mapped else GOLD, bold=True)
        c.save()
        c.translate(52, 113)
        move = t if phase == "motion" else float(phase == "end")
        if mapped:
            points = positions[frame_index if phase == "motion" else -1 if phase == "end" else 0]
            for i in active:
                c.drawCircle(*points[i], 22, paint(GOLD, alpha=.18))
        if 0 < move < 1 and mapped:
            start.draw(c, points, 1-move)
            end.draw(c, points, move)
        else:
            start.draw(c, start.xy, 1-move)
            end.draw(c, end.xy, move)
        if phase == "arrows":
            for i, track in enumerate(tracks):
                curve(c, track, COLORS[i % len(COLORS)], single, t)
        c.restore()
        return pixels
    def hold(frame, count):
        for i in range(0, count, FPS):
            yield frame, min(FPS, count-i)
    intro = "FOLLOW THE HIGHLIGHTED SITES" if mapped else "ILLUSTRATED OVERVIEW   /   SELECTED STRUCTURES ONLY"
    yield from hold(render("start", 0, intro), 36 if not number else 22)
    if mapped:
        status = "FISHHOOKS   /   ONE ELECTRON EACH" if single else "CURVED ARROWS   /   TWO ELECTRONS EACH"
        for i in range(1, 25):
            yield render("arrows", i/24, status), 1
        yield from hold(render("arrows", 1, status), 44)
    else:
        yield from hold(render("start", 0, intro), 36)
    for i in range(1, 25):
        t = i/25
        yield render("motion", t*t*(3-2*t), "SCHEMATIC MOTION" if mapped else intro, i), 1
    status = "AFTER TRANSFER" if mapped else intro
    if number == total-1:
        status = "FINAL STATE   /   SELECTED PATH" if mapped else "FINAL STRUCTURE   /   ILLUSTRATED OVERVIEW"
    yield from hold(render("end", 1, status), 57 if number == total-1 else 32)


def encode(info, drawings, steps, path):
    tmp = path.with_suffix(".partial.mp4")
    tick = 0
    info["times"] = []
    with av.open(str(tmp), "w") as output:
        stream = output.add_stream("libx264", rate=FPS)
        stream.width, stream.height, stream.pix_fmt = W, H, "yuv420p"
        stream.options = {"preset": "veryfast", "crf": "17", "bf": "0", "threads": "2"}
        for i, step in enumerate(steps):
            info["times"].append(round(tick/FPS, 3))
            for image, duration in frames(info, drawings[i], drawings[i+1], step, i):
                frame = av.VideoFrame.from_numpy_buffer(image, format="bgra")
                frame.pts = tick
                tick += duration
                output.mux(stream.encode(frame))
        frame = av.VideoFrame.from_numpy_buffer(image, format="bgra")
        frame.pts = tick
        output.mux(stream.encode(frame))
        output.mux(stream.encode())
    with av.open(str(tmp)) as video:
        stream = video.streams.video[0]
        assert (stream.width, stream.height) == (W, H)
        assert abs(float(stream.duration*stream.time_base)-tick/FPS) < .1
        info["duration"] = round(tick/FPS, 2)
    tmp.replace(path)


def needs_refinement(info, drawings, steps):
    """Identify first-pass clips with near-crossings or overlong captions."""
    for i, step in enumerate(steps):
        if step is None:
            continue
        if font(22, True).measureText(step.action) > W-104:
            return True
        a, b = drawings[i:i+2]
        if not np.isclose(np.median([np.linalg.norm(b.conf.GetPositions()[j]-b.conf.GetPositions()[k])
                                     for j, k in edges(b.mol)] or [1.5]), 1.5):
            return True
        left, right = np.triu_indices(len(a.xy), 1)
        x, y = a.xy[left]-a.xy[right], b.xy[left]-b.xy[right]
        delta = y-x
        t = np.clip(-(x*delta).sum(1)/np.maximum(.001, (delta*delta).sum(1)), 0, 1)
        gap = np.linalg.norm(x+t[:, None]*delta, axis=1)
        if np.any(gap < np.minimum(22, .85*np.minimum(np.linalg.norm(x, axis=1), np.linalg.norm(y, axis=1)))):
            return True
    return False


def lesson(job):
    course, unit, index, serial, refine = job
    pages, title, explanation, *inputs = CATALOG[course][unit][index]
    location = f"{course}   /   {'Ch.' if course == 'CHMB41' else 'L.'} {unit}   /   p. {pages}"
    report = _flow(inputs) if inputs else None
    if report:
        selected = _illustrated_path(report, course, unit, pages)
        paths = {int(n): list(g.itertuples()) for n, g in report["steps"].groupby("path")}
        assert len(paths) == len(report["candidates"])
    else:
        snapshots = _frames[course][unit][pages].split("|")
        paths = {n: [None]*(len(chain.split())-1) for n, chain in enumerate(snapshots, 1)}
        selected = 1
    entries = []
    for n, steps in paths.items():
        filename = f"{course}-{serial:03}-path-{n:02}.mp4"
        branch = f"Path {n} of {len(paths)}" if report else "Illustrated overview"
        if report:
            if len(paths) > 1:
                kind = ("Comparison" if report.get("branch_inputs") else
                        "Lecture path" if n == selected else "Alternative")
                branch = f"{kind}   /   {branch}"
            active = report.get("branch_inputs", {}).get(n, inputs)
            conditions = _conditions(active)
            products = _shown_products(active, report, n)
            assert not (Counter(map(Chem.CanonSmiles, products)) -
                        Counter(map(Chem.CanonSmiles, steps[-1].after.split("."))))
            actions = [s.action for s in steps]
            molecules = [_ledger_mol(steps[0].mapped_before)]
            for i, s in enumerate(steps):
                assert s.verified and s.independent_electrons == "pass"
                assert len(s.transfers) == len(s.drawing_arrows) > 0 and s.electrons_per_arrow in (1, 2)
                assert not i or s.mapped_before == steps[i-1].mapped_after
                a, b = molecules[-1], _ledger_mol(s.mapped_after)
                assert rdMolDescriptors.CalcMolFormula(a) == rdMolDescriptors.CalcMolFormula(b)
                assert Chem.GetFormalCharge(a) == Chem.GetFormalCharge(b)
                assert all((x.GetAtomicNum(), x.GetIsotope()) == (y.GetAtomicNum(), y.GetIsotope())
                           for x, y in zip(a.GetAtoms(), b.GetAtoms(), strict=True))
                molecules.append(b)
        else:
            conditions = _overall[course][unit][pages].split("|")[n-1]
            actions = _labels[course][unit][pages].split("|")[n-1].split(";")
            molecules = [Chem.MolFromSmiles(s) for s in snapshots[n-1].split()]
        assert len(actions) == len(steps) == len(molecules)-1
        info = dict(file=filename, title=title, location=location, branch=branch, conditions=conditions,
                    actions=actions, selected=n == selected, notes=explanation.split("|"),
                    number=serial, course=course, unit=unit,
                    guides=[s.arrow_guide for s in steps] if report else [],
                    products=list(products) if report else [],
                    mechanisms=list(dict.fromkeys(s.mechanism for s in steps)) if report else [],
                    arrows=sum(len(s.transfers) for s in steps if s is not None))
        protected = {i for s in steps if s for pair in s.transfers for site in pair
                     for i in (site if isinstance(site, tuple) else [site])}
        drawings = []
        for i, mol in enumerate(molecules):
            mol, indices = compact(mol, protected) if report else (mol, None)
            previous = drawings[-1] if drawings and report else None
            if previous:
                assert indices == list(previous.index)
            fixed = bool(previous and "resonance" in actions[i-1].lower() and edges(previous.mol) == edges(mol))
            layout = None
            if getattr(steps[0], "electron_layout_after", None):
                layout = steps[i-1].electron_layout_after if i else steps[0].electron_layout
            drawings.append(Drawing(mol, previous, indices, fixed, layout))
        if refine and (OUT/filename).exists() and not needs_refinement(info, drawings, steps):
            entries.append(json.loads((OUT/filename).with_suffix(".json").read_text("utf8")))
            continue
        encode(info, drawings, steps, OUT/filename)
        (OUT/filename).with_suffix(".json").write_text(json.dumps(info), "utf8")
        entries.append(info)
    return entries


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", nargs="+", type=int, help="One-based catalog numbers")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--index-only", action="store_true")
    parser.add_argument("--refine", action="store_true", help="Re-render first-pass clips with crowded motion or captions")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    jobs = [(course, unit, i) for course, catalog in CATALOG.items()
            for unit, rows in catalog.items() for i in range(len(rows))]
    entries = []
    if args.index_only:
        entries = [json.loads(p.read_text("utf8")) for p in sorted(OUT.glob("CHMB*-path-*.json"))]
        assert {e["number"] for e in entries} == set(range(1, len(jobs)+1))
        assert all((OUT/e["file"]).is_file() for e in entries)
    else:
        entries = render(jobs, args)
    if not args.only:
        template = (ROOT/"player.html").read_text("utf8")
        (OUT/"index.html").write_text(template.replace("/*CATALOG*/[]", json.dumps(entries).replace("<", "\\u003c")), "utf8")
    print(len(entries), "films;", sum(e["arrows"] for e in entries), "arrows")


def render(jobs, args):
    entries = []
    with ProcessPoolExecutor(args.workers) as pool:
        futures = {k: pool.submit(lesson, (*job, k, args.refine)) for k, job in enumerate(jobs, 1)
                   if not args.only or k in args.only}
        for k, future in futures.items():
            result = future.result()
            entries.extend(result)
            print(k, result[0]["title"], len(result), flush=True)
    return entries


if __name__ == "__main__":
    main()
