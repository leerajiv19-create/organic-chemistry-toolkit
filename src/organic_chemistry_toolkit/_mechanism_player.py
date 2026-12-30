"""Step through one generated arrow ledger at a time."""

from base64 import b64encode
from html import escape

from ._arrow_editor import _ledger_mol


def _changes(step):
    """Describe formal charge changes and transferred hydrogen by persistent index."""
    before, after = (_ledger_mol(text) for text in (step.mapped_before, step.mapped_after))
    if before.GetNumAtoms() != after.GetNumAtoms():
        raise ValueError("Atom count changed during replay.")
    notes = []
    for a, b in zip(before.GetAtoms(), after.GetAtoms(), strict=True):
        if (a.GetAtomicNum(), a.GetIsotope()) != (b.GetAtomicNum(), b.GetIsotope()):
            raise ValueError("An atom changed identity during replay.")
        label = f"{a.GetIsotope() or ''}{a.GetSymbol()}({a.GetIdx()})"
        if a.GetFormalCharge() != b.GetFormalCharge():
            notes.append(f"{label} charge {a.GetFormalCharge():+d} → {b.GetFormalCharge():+d}")
        if a.GetAtomicNum() == 1 and a.GetDegree() == b.GetDegree() == 1:
            old, new = (atom.GetNeighbors()[0].GetIdx() for atom in (a, b))
            if old != new:
                notes.append(f"{label} moves from atom {old} to {new}")
    return " · ".join(notes)


def _player(w, report, selected, *, overview=None, path_labels=None, spoilers=(), movie=None):
    from ._answer_key import _arrow_panel
    from ._arrow_editor import _canvas, _check, _parse, _scene, _sites
    from ._step_animation import _animation

    paths = {int(i): list(group.itertuples()) for i, group in report["steps"].groupby("path")}
    options = [(f"{i} · {path_labels[i]}", i) for i in paths] if path_labels else list(paths)
    path = w.Dropdown(description="Replay path", options=options,
                      value=selected if selected in paths else next(iter(paths)))
    play = w.Play(min=1, value=1, interval=3200, repeat=False)
    step = w.IntSlider(description="Arrow step", min=1, value=1, continuous_update=False)
    previous = w.Button(description="Previous step", icon="backward")
    following = w.Button(description="Next step", icon="forward")
    export = w.Button(description="Export CDXML", icon="download")
    caption, ledger, link = w.HTML(), w.HTML(), w.HTML()
    images = [w.Image(format="png", layout=w.Layout(width="49%")) for _ in range(2)]
    comparisons = w.VBox()
    panels = w.HBox(images)
    try:
        animation = _animation()
    except ImportError:
        animation = None
    animate = w.ToggleButton(description="Animate electrons", icon="play", disabled=animation is None)
    predict = w.ToggleButton(description="Predict first", icon="pencil")
    reveal = w.Button(description="Reveal transfer")
    attempt = w.Text(description="Arrows", placeholder="source>target; i-j>k", continuous_update=False)
    check = w.Button(description="Check prediction")
    feedback, prompt = w.HTML(), w.HTML()
    practice = w.VBox()
    film = w.VBox()
    canvas = None
    epoch = 0
    controls = w.HBox([animate, predict], layout=w.Layout(flex_flow="row wrap"))
    area = w.VBox([controls, practice, *([animation] if animation is not None else []), film])
    hidden = [caption, panels, ledger, comparisons, film, *spoilers]

    def visibility(*_):
        waiting = predict.value and not reveal.disabled
        for widget in hidden:
            widget.layout.display = "none" if waiting else ""
        if animation is not None:
            animation.layout.display = "" if animate.value and not waiting else "none"
        if animate.value:
            panels.layout.display = "none"
        practice.layout.display = "" if predict.value else "none"
        play.disabled = step.max == 1 or predict.value or animate.value
        if predict.value or animate.value:
            play.playing = False

    def show_answer(_):
        reveal.disabled = check.disabled = attempt.disabled = True
        if not animate.disabled:
            animate.value = True
        visibility()

    def validate(_):
        item = paths[path.value][step.value-1]
        mol = _ledger_mol(item.mapped_before)
        try:
            feedback.value = escape(_check(item, mol, _parse(attempt.value, _sites(mol, item))))
        except ValueError as exc:
            feedback.value = escape(str(exc))
            return
        show_answer(None)

    def clicked(widget, data, buffers):
        if data.get("epoch") == epoch and predict.value and not reveal.disabled:
            attempt.value += ("; " if attempt.value else "") + f"{data['from']}>{data['to']}"

    def edit(*_):
        if not predict.value or reveal.disabled:
            return
        feedback.value = ""
        if canvas is not None:
            item = paths[path.value][step.value-1]
            try:
                arrows = _parse(attempt.value, _sites(_ledger_mol(item.mapped_before), item))
            except ValueError:
                arrows = []
            canvas.arrows = [list(pair) for pair in arrows]

    def prepare(*_):
        nonlocal canvas, epoch
        epoch += 1
        reveal.disabled = check.disabled = attempt.disabled = False
        feedback.value = attempt.value = ""
        comparisons.children = ()
        if predict.value:
            item = paths[path.value][step.value-1]
            kind = "one-electron fishhooks" if item.electrons_per_arrow == 1 else "electron pairs"
            prompt.value = (f"<b>Step {step.value} · Predict the {kind}.</b> Select a source and destination "
                            "for each arrow, or type atom numbers and bonds. Separate arrows with ;")
            mol = _ledger_mol(item.mapped_before)
            if canvas is None and animation is not None:
                canvas = _canvas()
                canvas.on_msg(clicked)
            scene = _scene(mol, item)
            if canvas is not None:
                canvas.arrows = []
                canvas.scene = dict(scene, epoch=epoch)
            practice.children = (prompt, canvas if canvas is not None else w.HTML(scene["svg"]),
                                 w.HBox([attempt, check, reveal], layout=w.Layout(flex_flow="row wrap")), feedback)
        visibility()

    def render(*_):
        comparisons.children = ()
        rows = paths[path.value]
        item = rows[step.value-1]
        verified = bool(item.verified and item.independent_electrons == "pass"
                        and item.electrons_per_arrow in (1, 2) and item.drawing_arrows)
        if not verified:
            predict.value = animate.value = False
        predict.disabled = not verified
        animate.disabled = not verified or animation is None
        if animation is not None:
            animation.scene = {}
        previous.disabled = step.value == 1
        following.disabled = step.value == len(rows)
        caption.value = (f"<b>Step {item.step} of {len(rows)} · {escape(item.action)}</b><br>"
                         f"{escape(item.arrow_guide)}")
        try:
            changes = _changes(item)
            start, end = ({}, {}) if not animate.disabled else (None, None)
            images[0].value = _arrow_panel(item, full=True, animation=start)
            images[1].value = _arrow_panel(item, full=True, after=True, animation=end)
            if start:
                animation.scene = dict(start, after=end["image"], guide=item.arrow_guide,
                                       result=item.action, step=step.value, path=path.value)
        except (ValueError, RuntimeError) as exc:
            images[0].value = images[1].value = b""
            predict.value = animate.value = False
            predict.disabled = animate.disabled = True
            ledger.value = f"Frame unavailable: {escape(str(exc))}"
            return
        ledger.value = (
            f"{escape(changes)}<br>Ledger charge: {item.charge:+d} · Electrons: {item.electrons} · "
            f"Independent count: {escape(item.independent_electrons)}"
            "<details><summary>All mapped fragments · SMILES map = drawing index + 1</summary>"
            f"Before: <code>{escape(item.mapped_before)}</code><br>"
            f"After: <code>{escape(item.mapped_after)}</code></details>")
        prepare()

    def load(*_):
        link.value = ""
        play.playing = False
        step.value = 1
        play.max = step.max = len(paths[path.value])
        play.disabled = step.disabled = step.max == 1
        render()
        if overview is not None:
            overview(paths[path.value])
        if movie is not None:
            film.children = tuple(movie(paths[path.value]))

    def move(button):
        play.playing = False
        step.value += 1 if button is following else -1

    def download(_):
        from ._mechanism_cdxml import _cdxml

        try:
            data = b64encode(_cdxml(report, path.value)).decode("ascii")
        except (ValueError, RuntimeError) as exc:
            link.value = f"Export unavailable: {escape(str(exc))}"
            return
        link.value = (f'<a download="mechanism-path-{path.value}.cdxml" '
                      f'href="data:chemical/x-cdxml;base64,{data}">Download path {path.value} (.cdxml)</a>')

    animate.observe(visibility, "value")
    predict.observe(prepare, "value")
    reveal.on_click(show_answer)
    check.on_click(validate)
    attempt.observe(edit, "value")
    play.observe(lambda change: setattr(step, "value", change["new"]), "value")
    step.observe(lambda change: setattr(play, "value", change["new"]), "value")
    step.observe(render, "value")
    path.observe(load, "value")
    previous.on_click(move)
    following.on_click(move)
    export.on_click(download)
    content = [w.HBox([path, export, link]), w.HBox([previous, play, following, step]),
               caption, panels, area, ledger]
    if overview is not None:
        before = w.Button(description="Resonance before")
        after = w.Button(description="Resonance after")

        def compare(button):
            from ._resonance_player import _explore
            play.playing = False
            item = paths[path.value][step.value-1]
            state = item.mapped_before if button is before else item.mapped_after
            comparisons.children = ()
            try:
                result = _explore(w, state)
            except (ValueError, RuntimeError) as exc:
                result = w.HTML(f"Comparison unavailable: {escape(str(exc))}")
            comparisons.children = (w.HTML(f"<b>{button.description} step {item.step}</b>"), result)

        before.on_click(compare)
        after.on_click(compare)
        buttons = w.HBox([before, after])
        hidden.append(buttons)
        content.extend([buttons, comparisons])
    load()
    return w.VBox(content)
