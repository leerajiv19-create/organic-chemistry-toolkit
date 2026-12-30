"""Optional, on-demand comparisons within a single mapped lecture state."""
from io import BytesIO

from rdkit import Chem

from ._arrow_editor import _ledger_mol
from ._independent_review import _electron_check
from ._resonance_reasoning import _alkali_spectator, _drawing_forms, _same_inventory


def _moves(left, right):
    """Find one alternating electron path or cycle; never join disconnected edits."""
    if not _same_inventory(left, right):
        return ()
    edges = {}
    for bond in left.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        other = right.GetBondBetweenAtoms(a, b)
        if other is None:
            return ()
        delta = other.GetBondTypeAsDouble() - bond.GetBondTypeAsDouble()
        if delta:
            if abs(delta) != 1:
                return ()
            edges.setdefault(a, []).append((b, delta))
            edges.setdefault(b, []).append((a, delta))
    if not edges or max(map(len, edges.values())) > 2:
        return ()
    ends = [a for a in edges if len(edges[a]) == 1]
    if len(ends) not in (0, 2):
        return ()
    for start in ends or [min(edges)]:
        for neighbor, sign in edges[start]:
            chain = [start, neighbor]
            signs = [sign]
            while chain[-1] != start:
                more = [(a, d) for a, d in edges[chain[-1]] if a != chain[-2]]
                if not more:
                    break
                a, d = more[0]
                chain.append(a)
                signs.append(d)
            if set(chain) != set(edges) or any(x == y for x, y in zip(signs, signs[1:])):
                continue
            if not ends and (sign > 0 or signs[-1] < 0):
                continue
            bonds = list(zip(chain, chain[1:]))
            sources = [b for b, d in zip(bonds, signs) if d < 0]
            targets = [b for b, d in zip(bonds, signs) if d > 0]
            if sign > 0:
                sources.insert(0, start)
            if signs[-1] < 0:
                targets.append(chain[-1])
            moves = [(s, t, .4) for s, t in zip(sources, targets, strict=True)]
            if _electron_check(left, moves, right) == "pass":
                return moves
    return ()


def _panel(form, moves, number, *, tracks=None):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from .mechanisms import _mechanism_figure
    copy = Chem.Mol(form)
    copy.SetBoolProp("_fixed_electron_layout", True)
    size = (9, 5)
    fig = _mechanism_figure(copy, moves, True, f"Contributor {number}", size, False,
                            figure=Figure(figsize=size, dpi=110), route_arrows=True)
    canvas = FigureCanvasAgg(fig)
    output = BytesIO()
    canvas.print_png(output)
    if tracks is not None:
        # Arc3's first segment is a quadratic Bézier. Use the actual routed,
        # shortened shaft, converting display coordinates to PNG pixels.
        for arrow in fig.axes[0].patches:
            vertices = arrow.get_transform().transform(arrow.get_path().vertices[:3])
            vertices[:, 1] = canvas.get_width_height()[1] - vertices[:, 1]
            tracks.append(vertices)
    fig.clear()
    return output.getvalue()


def _pair_frame(source, tracks, fraction):
    """Overlay simultaneous electron pairs; never interpolate the structure."""
    from PIL import Image, ImageDraw

    with Image.open(BytesIO(source)) as image:
        draw = ImageDraw.Draw(image)
        t = fraction
        for a, bend, b in tracks:
            x, y = (1-t)**2 * a + 2*t*(1-t) * bend + t**2 * b
            for cx in (x-4, x+4):
                draw.ellipse((cx-4, y-4, cx+4, y+4), fill="#ffce47", outline="#392b05")
        output = BytesIO()
        image.save(output, format="PNG", compress_level=1)
        return output.getvalue()


def _explore(w, mapped):
    from .electron_flow import _point
    mol = _ledger_mol(mapped)
    for atom in mol.GetAtoms():
        if atom.GetNumRadicalElectrons() or (
                not _alkali_spectator(atom) and atom.GetAtomicNum() not in (1, 6, 7, 8, 9, 15, 16, 17, 35, 53)):
            return w.HTML("This viewer covers closed-shell main-group drawings only.")
    forms, capped = _drawing_forms(mol, limit=24, playback=True)
    pairs = {}
    for j, right in enumerate(forms):
        for i, left in enumerate(forms[:j]):
            moves = _moves(left, right)
            if moves:
                pairs[i, j] = moves
    count = f"{len(forms)} modeled drawing(s)" + (" · search capped" if capped else "")
    if not pairs:
        return w.HTML(count + ". No independently checked pair shift found for this state.")
    choices = w.Dropdown(description="Compare", options=[
        (f"{i+1} ↔ {j+1}", (i, j)) for i, j in pairs])
    images = [w.Image(format="png", layout=w.Layout(width="47%")) for _ in range(2)]
    caption = w.HTML()
    animate = w.Checkbox(description="Animate electron pairs", indent=False)
    play = w.Play(min=0, max=20, interval=160, repeat=False)
    frame = w.IntSlider(description="Frame", min=0, max=play.max)
    w.link((play, "value"), (frame, "value"))
    movie = w.Image(format="png", layout=w.Layout(width="100%", max_width="990px"))
    comparison = w.HTML()
    player = w.VBox([w.HBox([play, frame]), w.HTML(
        "Gold dots trace pairs together. All nuclei, including H, stay fixed. "
        "Bond orders and charges switch together at the last frame."), comparison, movie],
        layout=w.Layout(width="100%"))
    stills = [images[0], w.HTML("<h2>↔</h2>"), images[1]]
    pictures = w.HBox(stills, layout=w.Layout(align_items="center"))
    tracks = []

    def show_frame(*_):
        if not animate.value:
            return
        if frame.value == frame.max:
            movie.value = images[1].value
        elif frame.value == 0:
            movie.value = images[0].value
        else:
            movie.value = _pair_frame(images[0].value, tracks, (frame.value-1)/(frame.max-2))

    def reset(*_):
        play.playing = False
        frame.value = 0
        pictures.children = (player,) if animate.value else tuple(stills)
        show_frame()

    def render(*_):
        i, j = choices.value
        moves = pairs[i, j]
        comparison.value = f"<b>Contributor {i+1} ↔ Contributor {j+1}</b>"
        tracks.clear()
        images[0].value = _panel(forms[i], moves, i+1, tracks=tracks)
        images[1].value = _panel(forms[j], None, j+1)
        caption.value = " · ".join(f"{k}: {_point(s)} → {_point(t)}"
                                   for k, (s, t, _) in enumerate(moves, 1))
        reset()

    render()
    choices.observe(render, "value")
    frame.observe(show_frame, "value")
    animate.observe(reset, "value")
    intro = w.HTML(count + ". Same nuclei, different electron placement. "
                   "Polar π bonds can include minor, electron-deficient carbon drawings. "
                   "Only checked single-path shifts are listed. These are not reaction steps.")
    return w.VBox([w.VBox([intro, animate]), choices, pictures, caption])
