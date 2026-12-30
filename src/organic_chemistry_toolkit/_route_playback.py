"""Two-stage enolate replay for the HTML shared by Compare routes and Freeform."""

from base64 import b64encode
from html import escape
import json

from ._step_animation import _ESM


_DOCUMENT = """<!doctype html><meta charset="utf-8">
<style>
body { margin:0; font:14px system-ui; background:white; color:#11273b }
nav { display:flex; gap:6px; margin:6px 0; flex-wrap:wrap }
nav button { padding:6px; cursor:pointer }
button[aria-pressed=true] { background:#11273b; color:white }
</style>
<nav aria-label="Reaction stage"></nav><main></main>
<script type="module">
""" + _ESM + """
// Adapt the course player's scene subscription to two local, immutable frames.
const scenes = SCENES_JSON;
const nav = document.querySelector("nav");
let active = 0, load;
const model = {
  get: () => scenes[active],
  on: (_, fn) => { load = fn; },
  off: () => { load = null; }
};
const dispose = render({model, el:document.querySelector("main")});
scenes.forEach((scene, i) => {
  const button = document.createElement("button");
  button.textContent = `${i+1}. ${scene.result}`;
  button.setAttribute("aria-pressed", i === active);
  button.onclick = () => {
    nav.children[active].setAttribute("aria-pressed", false);
    active = i;
    button.setAttribute("aria-pressed", true);
    load();
  };
  nav.append(button);
});
window.addEventListener("pagehide", dispose, {once:true});
</script>"""


def _playback(frames):
    """Keep the original path IDs and render both states from the checked ledger."""
    from ._answer_key import _arrow_panel

    panels = []
    for path, group in frames.groupby("path", sort=False):
        scenes, drawings = [], []
        for row in group.itertuples():
            start, end = {}, {}
            png = _arrow_panel(row, full=True, animation=start)
            _arrow_panel(row, full=True, after=True, animation=end)
            scenes.append(dict(start, after=end["image"], guide=row.arrow_guide,
                               result=row.action, step=row.step, path=path))
            drawings.append(
                f"<p><b>Path {path}, step {row.step} · {escape(row.action)}</b><br>"
                f"{escape(row.arrow_guide)}</p>"
                f'<img alt="Electron flow" style="max-width:100%" '
                f'src="data:image/png;base64,{b64encode(png).decode("ascii")}">'
            )
        # HTML widgets do not execute inline scripts. Isolate the player from
        # the notebook and from any other route column; no external resources.
        data = json.dumps(scenes, allow_nan=False).replace("<", r"\u003c")
        document = _DOCUMENT.replace("SCENES_JSON", data)
        source = b64encode(document.encode()).decode("ascii")
        first = group.iloc[0]
        label = f"Path {path} · alpha C[{first.alpha}] · capture at {first['mode']}[{first.site}]"
        panels.append(
            f"<h4>{label}</h4>"
            f'<iframe title="{label}" sandbox="allow-scripts" '
            'style="display:block;border:0;width:100%;max-width:924px;aspect-ratio:9/7;'
            'box-sizing:content-box;min-height:460px;height:auto" '
            f'src="data:text/html;base64,{source}"></iframe>'
            + "".join(drawings)
        )
    return "".join(panels)
