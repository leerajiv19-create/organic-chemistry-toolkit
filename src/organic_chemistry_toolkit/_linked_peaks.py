"""Notebook links between predicted NMR rows and the original RDKit atom indices."""

from base64 import b64encode
from collections import defaultdict
from html import escape
from math import ceil, floor, isfinite

import pandas as pd
from rdkit.Chem.Draw import rdMolDraw2D


_ESM = """
export function render({model, el}) {
  const images = model.get("panels").map(({width, height, alt, targets}) => {
    const box = document.createElement("div");
    box.style.cssText = `position:relative;width:100%;max-width:${width}px;margin:auto`;
    const img = document.createElement("img");
    img.alt = alt;
    img.style.cssText = "display:block;width:100%;height:auto";
    box.append(img);
    for (const [key, label, x, y, w, h] of targets) {
      const button = document.createElement("button");
      button.type = "button";
      button.title = label;
      button.setAttribute("aria-label", label);
      button.style.cssText = `position:absolute;background:transparent;border:0;padding:0;
        cursor:pointer;transform:translate(-50%,-50%);left:${100*x/width}%;top:${100*y/height}%;
        width:${100*w/width}%;height:${100*h/height}%;min-width:0`;
      button.onfocus = () => button.style.outline = "2px solid #175d78";
      button.onblur = () => button.style.outline = "";
      button.onclick = () => model.send({pick:key});
      box.append(button);
    }
    el.append(box);
    return img;
  });
  const update = () => images.forEach((img, i) => {
    img.src = "data:image/svg+xml;base64," + model.get("pictures")[i];
  });
  update();
  model.on("change:pictures", update);
  return () => model.off("change:pictures", update);
}
"""


def _linked_peaks(mol, frame, kind):
    """Use row order for display and atom IDs for links, never nearest-shift matching."""
    import anywidget
    import ipywidgets as w
    import traitlets

    if kind not in ("1H", "13C"):
        raise ValueError("Choose 1H or 13C for linked NMR predictions.")

    class _Diagram(anywidget.AnyWidget):
        _esm = _ESM
        panels = traitlets.List().tag(sync=True)
        pictures = traitlets.List().tag(sync=True)

    rows = list(frame.itertuples(index=False))
    by_atom, by_shift = defaultdict(list), defaultdict(list)
    choices = {"clear": "Clear selection"}
    links = {"clear": []}
    for i, row in enumerate(rows):
        for atom in row.atoms:
            by_atom[atom].append(i)
        ppm = row.position
        shift = "unplaced"
        if pd.notna(ppm) and isfinite(ppm):
            by_shift[float(ppm)].append(i)
            shift = f"{ppm:g} ppm"
        atoms = ", ".join(map(str, row.atoms))
        choices[f"row:{i}"] = f"Row {i+1} · {shift} · {row.environment} · atoms {atoms}"
        links[f"row:{i}"] = [i]

    # Draw once. Keep SVG in image context, never parse molecule labels as notebook DOM.
    drawer = rdMolDraw2D.MolDraw2DSVG(440, 230)
    drawer.drawOptions().addAtomIndices = True
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    structure = drawer.GetDrawingText().split("</svg>")[0]
    atom_targets = []
    for atom in sorted(by_atom):
        point = drawer.GetDrawCoords(int(atom))
        key = f"atom:{atom}"
        choices[key] = f"Atom {atom} ({mol.GetAtomWithIdx(int(atom)).GetSymbol()})"
        links[key] = by_atom[atom]
        atom_targets.append([key, choices[key], point.x, point.y, 26, 26])

    shifts = sorted(by_shift, reverse=True)
    low = floor(min([0, *shifts]))
    high = ceil(max([12 if kind == "1H" else 220, *shifts]))
    axis = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 720 148" width="720" height="148">'
            '<rect width="720" height="148" fill="white"/>'
            '<path d="M36 100H684" stroke="#435563"/>')
    for tick in range(7):
        ppm = high - tick * (high - low) / 6
        axis += (f'<text x="{36+108*tick}" y="124" fill="#243847" text-anchor="middle" '
                 f'font-size="16">{ppm:.1f}</text>')
    axis += '<text x="360" y="144" text-anchor="middle">δ / ppm</text>'
    line_targets = []
    xs = [36 + 648 * (high - ppm) / (high - low) for ppm in shifts]
    for i, (ppm, x) in enumerate(zip(shifts, xs)):
        key = f"line:{i}"
        group = by_shift[ppm]
        choices[key] = f"Line {ppm:g} ppm · rows " + ", ".join(str(j+1) for j in group)
        links[key] = group
        left = max(x - 12, (xs[i-1] + x) / 2) if i else x - 12
        right = min(x + 12, (xs[i+1] + x) / 2) if i+1 < len(xs) else x + 12
        line_targets.append([key, choices[key], (left+right)/2, 55, right-left, 96])

    panels = [
        dict(width=440, height=230, alt="Structure with zero-based atom indices", targets=atom_targets),
        dict(width=720, height=148, alt=f"Predicted {kind} positions in ppm", targets=line_targets),
    ]
    diagram = _Diagram(panels=panels, layout=w.Layout(width="100%"))
    control = w.Dropdown(description="Inspect", options=[(v, k) for k, v in choices.items()],
                         layout=w.Layout(width="100%"))
    hint = (f"<b>{kind} predictions</b> · Equal markers show positions, not intensities. "
            "Shared lines select all coincident rows. ")
    if kind == "1H":
        hint += "Indices identify H-bearing atoms. Split CH₂ pairs are unordered. "
    if not rows:
        hint += "No predicted signals."
    elif not shifts:
        hint += "No placed shifts."
    help_text = w.HTML(hint + "<br>Click an indexed site or line, or choose a row, atom or line in Inspect.")
    details = w.HTML()

    def update(change):
        selected = set(links[control.value])
        molecule = structure
        for key, _, x, y, *_ in atom_targets:
            if selected.intersection(links[key]):
                molecule += (f'<circle cx="{x}" cy="{y}" r="12" stroke="#b51b69" stroke-width="3" '
                             'fill="#b51b69" fill-opacity=".14"/>')
        plot = axis
        for x, (key, *_) in zip(xs, line_targets):
            on = selected.intersection(links[key])
            color, width = ("#b51b69", 5) if on else ("#175d78", 2)
            plot += f'<path d="M{x} 14V100" stroke="{color}" stroke-width="{width}"/>'
        diagram.pictures = [b64encode((svg + "</svg>").encode()).decode() for svg in (molecule, plot)]
        labels = []
        for i in range(len(rows)):
            label = escape(choices[f"row:{i}"])
            labels.append(f"<strong>Selected: {label}</strong>" if i in selected else label)
        details.value = '<div aria-live="polite">' + "<br>".join(labels) + "</div>"

    def pick(_, msg, buffers):
        key = msg.get("pick") if isinstance(msg, dict) else None
        if isinstance(key, str) and key in links:
            control.value = key

    def snapshot():
        images = "".join(
            f'<img alt="{panel["alt"]}" style="display:block;max-width:100%;margin:auto" '
            f'src="data:image/svg+xml;base64,{data}">'
            for panel, data in zip(panels, diagram.pictures)
        )
        return hint + images + details.value

    control.observe(update, names="value")
    diagram.on_msg(pick)
    update(None)
    view = w.VBox([help_text, diagram, control, details])
    view._report_html = snapshot
    return view
