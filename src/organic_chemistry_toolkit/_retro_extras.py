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


def _ai_routes(target, count, inventory=None):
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
        raise RuntimeError(result.stderr.strip().splitlines()[-1] if result.stderr.strip() else "AI search failed")
    return _review_routes(json.loads(result.stdout), target, count, inventory)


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
        if step and step["check"] == "exact_match" and _ai_key(step["forward_product"]) == product:
            matches.append(step)
    return matches


def _ai_key(smiles):
    """Parse worker SMILES locally; never resolve a failed parse as a name."""
    if not isinstance(smiles, str) or not smiles.strip() or len(smiles.split()) != 1:
        raise ValueError("Invalid AI structure.")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Invalid AI structure.")
    return _syn_key(mol)


def _proposal_steps(route):
    if not isinstance(route, (list, tuple)) or not route:
        raise ValueError("AI route does not end at the requested target.")
    for pair in route:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError("Invalid AI step.")
        product, inputs = pair
        if not isinstance(inputs, (list, tuple)) or not inputs:
            raise ValueError("Invalid AI precursors.")
        yield _ai_key(product), tuple(sorted(map(_ai_key, inputs)))


def _required_stock(steps, target):
    """Walk all branches backwards. A shared intermediate needs one producer."""
    needed = {target}
    produced = set()
    for product, inputs in reversed(steps):
        if product not in needed or product in produced:
            return None  # Unused or duplicate step.
        produced.add(product)
        if produced.intersection(inputs):
            return None  # Self-loop, cycle or precursor made after use.
        needed.remove(product)
        needed.update(inputs)
    return tuple(sorted(needed))


def _audit_inventory(review, stock):
    """Compare reviewed proposal leaves to user stock, never to the ZINC snapshot.

    Stock is an iterable of SMILES or None when no inventory was supplied.
    Even a complete replay with matching leaves is only an AI proposal: planner
    budgets, protection rules and carbon provenance are separate checks.
    """
    if review.empty:
        return review
    if isinstance(stock, str):
        raise ValueError("Supply inventory as a collection of SMILES.")
    inventory = None if stock is None else set(map(_ai_key, stock))
    frame = review.copy()
    frame["missing_stock"] = [
        None if inventory is None or leaves is None else tuple(sorted(set(leaves) - inventory))
        for leaves in frame.required_stock
    ]
    frame["exact_stock"] = pd.array(
        [None if missing is None else not missing for missing in frame.missing_stock], dtype="boolean"
    )
    frame["proposal_status"] = [
        "disconnected or redundant" if not row.connected else
        "unverified replay" if not row.all_steps_replayed else
        "stock unchecked" if inventory is None else
        "missing stock" if row.missing_stock else "replayed from stock"
        for row in frame.itertuples()
    ]
    return frame


def _review_routes(routes, target, count, inventory=None):
    """Review exact-target AI proposals without treating them as inventory plans."""
    if not isinstance(routes, (list, tuple)):
        raise ValueError("Invalid AI routes.")
    target = _ai_key(target)

    rows = []
    checks = {}
    for number, route in enumerate(routes[:count], 1):
        steps = list(_proposal_steps(route))
        if steps[-1][0] != target:
            raise ValueError("AI route does not end at the requested target.")
        leaves = _required_stock(steps, target)
        for index, (product, inputs) in enumerate(steps, 1):
            pair = (inputs, product)
            if leaves is not None and pair not in checks:
                checks[pair] = _replay(inputs, product)
            matches = checks[pair] if leaves is not None else ()
            rows.append(dict(
                route=number, step=index, inputs=inputs, product=product,
                source="AI proposal", connected=leaves is not None, required_stock=leaves,
                exact_replay=matches[0]["reaction"] if matches else "unverified",
                matching_templates=tuple(step["reaction"] for step in matches),
                cautions=tuple(dict.fromkeys(c for step in matches for c in step["cautions"])),
            ))
    frame = pd.DataFrame(rows)
    if not frame.empty:
        frame["all_steps_replayed"] = frame.exact_replay.ne("unverified").groupby(frame.route).transform("all")
    return _audit_inventory(frame, inventory)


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

    initial = target.value.strip()
    widget = Editor(smiles="" if initial == "?" or initial.startswith("formula:") else initial,
                    origin=_editor_origin())
    widget.observe(lambda _: setattr(target, "value", widget.smiles), names="revision")
    return widget
