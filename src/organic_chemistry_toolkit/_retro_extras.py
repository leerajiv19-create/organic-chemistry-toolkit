"""Optional local dashboard integrations. Imports stay lazy for normal installs."""

import json
import os
from pathlib import Path
import subprocess

import pandas as pd
from rdkit import Chem

from ._frontier import _patterns
from .planning import _syn_key
from .registry import reaction_registry
from .route_planner import _step


def _ai_routes(target, count):
    executable = "Scripts/python.exe" if os.name == "nt" else "bin/python"
    python = Path.home() / ".venv-retro" / executable
    if not python.is_file() or not (Path.home() / ".octk/aizynthfinder/config.yml").is_file():
        raise ValueError("Set up the optional local AiZynthFinder environment and stock first.")
    worker = Path(__file__).with_name("_retro_worker.py")
    result = subprocess.run(
        [str(python), "-I", "-X", "utf8", str(worker)],
        input=json.dumps(target), capture_output=True, encoding="utf8", timeout=150,
    )
    if result.returncode:
        raise RuntimeError(result.stderr.strip().splitlines()[-1] if result.stderr else "AI search failed")
    return _review_routes(json.loads(result.stdout), target, count)


def _replay(inputs, product):
    """Check the proposed reactants directly, including forward-only templates."""
    if len(inputs) not in (1, 2) or product in inputs:
        return []
    mols = tuple(map(Chem.MolFromSmiles, inputs))
    matches = []
    for name in reaction_registry:
        patterns = _patterns(name)
        if len(patterns) != len(inputs) or not any(
            all(m.HasSubstructMatch(p) for m, p in zip(order, patterns))
            for order in (mols, mols[::-1])
        ):
            continue
        step = _step(inputs, name, product, "Independent forward check of an AI proposal.")
        if step and step["check"] == "exact_match":
            matches.append(step)
    return matches


def _review_routes(routes, target, count):
    def key(smiles):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError("Invalid AI structure.")
        return _syn_key(mol)

    rows = []
    checks = {}
    for number, route in enumerate(routes[:count], 1):
        if not route or key(route[-1][0]) != key(target):
            raise ValueError("AI route does not end at the requested target.")
        for index, (product, inputs) in enumerate(route, 1):
            product = key(product)
            inputs = tuple(sorted(map(key, inputs)))
            pair = (inputs, product)
            if pair not in checks:
                checks[pair] = _replay(inputs, product)
            matches = checks[pair]
            rows.append(dict(
                route=number, step=index, inputs=inputs, product=product,
                exact_replay=matches[0]["reaction"] if matches else "unverified",
                matching_templates=tuple(step["reaction"] for step in matches),
                cautions=tuple(dict.fromkeys(c for step in matches for c in step["cautions"])),
            ))
    frame = pd.DataFrame(rows)
    if not frame.empty:
        frame["all_steps_replayed"] = frame.exact_replay.ne("unverified").groupby(frame.route).transform("all")
    return frame


def _drawing(target):
    import anywidget
    import traitlets
    from ._editor import _editor_origin

    class Editor(anywidget.AnyWidget):
        origin = traitlets.Unicode().tag(sync=True)
        smiles = traitlets.Unicode().tag(sync=True)
        molfile = traitlets.Unicode().tag(sync=True)
        _esm = """
        export function render({ model, el }) {
          const frame = document.createElement("iframe");
          const origin = model.get("origin");
          frame.src = origin;
          frame.title = "Draw a molecule";
          frame.style = "width:100%;height:580px;border:0";
          function load() {
            frame.contentWindow.postMessage({type:"octk-load", smiles:model.get("smiles")}, origin);
          }
          function receive(event) {
            if (event.origin !== origin || event.source !== frame.contentWindow) return;
            if (event.data?.type === "octk-ready") {
              load();
            } else if (event.data?.type === "octk-target") {
              model.set({smiles:event.data.smiles, molfile:event.data.molfile,
                         revision:model.get("revision") + 1});
              model.save_changes();
            }
          }
          window.addEventListener("message", receive);
          model.on("change:load_id", load);
          el.append(frame);
          return () => {
            window.removeEventListener("message", receive);
            model.off("change:load_id", load);
          };
        }
        """

        load_id = traitlets.Int().tag(sync=True)
        revision = traitlets.Int().tag(sync=True)

    widget = Editor(smiles=target.value, origin=_editor_origin())
    widget.observe(lambda _: setattr(target, "value", widget.smiles), names="revision")
    return widget
