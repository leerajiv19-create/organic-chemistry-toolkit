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


def _player(w, report, selected, *, overview=None, path_labels=None):
    from ._answer_key import _arrow_panel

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

    def render(*_):
        comparisons.children = ()
        rows = paths[path.value]
        item = rows[step.value-1]
        previous.disabled = step.value == 1
        following.disabled = step.value == len(rows)
        caption.value = (f"<b>Step {item.step} of {len(rows)} · {escape(item.action)}</b><br>"
                         f"{escape(item.arrow_guide)}")
        try:
            changes = _changes(item)
            images[0].value = _arrow_panel(item, full=True)
            images[1].value = _arrow_panel(item, full=True, after=True)
        except (ValueError, RuntimeError) as exc:
            images[0].value = images[1].value = b""
            ledger.value = f"Frame unavailable: {escape(str(exc))}"
            return
        ledger.value = (
            f"{escape(changes)}<br>Ledger charge: {item.charge:+d} · Electrons: {item.electrons} · "
            f"Independent count: {escape(item.independent_electrons)}"
            "<details><summary>All mapped fragments · SMILES map = drawing index + 1</summary>"
            f"Before: <code>{escape(item.mapped_before)}</code><br>"
            f"After: <code>{escape(item.mapped_after)}</code></details>")

    def load(*_):
        link.value = ""
        play.playing = False
        step.value = 1
        play.max = step.max = len(paths[path.value])
        play.disabled = step.disabled = step.max == 1
        render()
        if overview is not None:
            overview(paths[path.value])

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

    load()
    play.observe(lambda change: setattr(step, "value", change["new"]), "value")
    step.observe(lambda change: setattr(play, "value", change["new"]), "value")
    step.observe(render, "value")
    path.observe(load, "value")
    previous.on_click(move)
    following.on_click(move)
    export.on_click(download)
    content = [w.HBox([path, export, link]), w.HBox([previous, play, following, step]),
               caption, w.HBox(images), ledger]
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
        content.extend([w.HBox([before, after]), comparisons])
    return w.VBox(content)
