"""Editable approach laboratory for the notebook dashboard."""

from html import escape

import pandas as pd

from ._approach import _approach


_examples = {
    "Trans-1-bromo-2-methylcyclohexane": ("chair", "Br[C@H]1[C@H](C)CCCC1"),
    "Cis-1-bromo-2-methylcyclohexane": ("chair", "Br[C@H]1[C@@H](C)CCCC1"),
    "Bromoethane": ("acyclic", "CCBr"),
    "Butan-2-one": ("carbonyl", "CCC(C)=O"),
    "Alpha-methoxy aldehyde": ("compare", "CO[C@H](C)C=O"),
}


def _table(rows):
    table = pd.DataFrame(rows).to_html(index=False, na_rep="—", border=0)
    return f'<div style="overflow:auto;max-height:330px">{table}</div>'


def _render(report):
    rows = report["measurements"]
    energies = report["relative_kcal_mol"]
    text = [f"<b>{report['converged']}/{report['requested']} converged</b> · "
            f"ETKDGv3 seed 42 · {report['force_field']} · zero-based atom IDs"]
    if "center" in report:
        text.append(f"Carbonyl C{report['center']} · priorities 1→3: {report['priority_atoms']}")
        ranges = []
        for face in ("Re", "Si"):
            values = [r["clearance_A"] for r in rows if r["face"] == face]
            ranges.append(f"{face} {min(values):.3f} to {max(values):.3f}")
        text.append("Sampled clearance range (Å): " + "; ".join(ranges))
    else:
        aligned = sorted({r["beta"] for r in rows if r["aligned"]})
        text.append(f"Aligned beta carbons: {aligned or 'none observed'}")
    text.extend(report["notes"])
    if "models" in report:
        text.append("<b>Imposed poses · model matches</b>: " + "; ".join(
            f"{r['model']} → {r['face']}" for r in report["models"] if r["matches_model"]))
        text.append(_table(report["models"]))
    text.append("<b>Sampled geometry</b> · ΔE in kcal/mol, distances in Å. "
                "Nearest = atom with least surface clearance; contacts = overlapping atoms.")
    text.append(_table([{"ΔE": energies[r["id"]], **r} for r in rows]))
    return "<br>".join(text)


def _approach_view(w, shared, field, button, line):
    example = field(w.Dropdown, "Example", options=list(_examples))
    load = button("Load example", "refresh")
    mode = field(w.Dropdown, "Analysis", options={
        "E2 · trans diaxial": "chair", "E2 · acyclic anti": "acyclic",
        "Carbonyl faces": "carbonyl", "Polar Felkin-Anh vs chelation": "compare"})
    substrate = field(w.Text, "Substrate", value=_examples[example.value][1])
    count = field(w.BoundedIntText, "Conformers", min=1, max=128, value=32)
    radius = field(w.BoundedFloatText, "Probe radius (Å)", min=0.5, max=2.5, step=0.1, value=1.2)
    run = button("Analyze approach", "play", True)
    send = button("Open in Workspace", "pencil")
    output = w.HTML()

    def reset(_):
        mode.value, substrate.value = _examples[example.value]
        count.value, radius.value = 32, 1.2

    def analyze(_):
        try:
            report = _approach(substrate.value, mode.value, count.value, radius.value)
            output.value = _render(report)
            shared["result_callback"](report)
        except (ValueError, RuntimeError) as exc:
            output.value = "Cannot analyze: " + escape(str(exc))

    def transfer(_):
        try:
            shared["send_to"](substrate.value.strip(), "Workspace")
        except ValueError as exc:
            output.value = escape(str(exc))

    load.on_click(reset)
    send.on_click(transfer)
    run.on_click(analyze)
    def clear(_):
        if output.value:
            output.value = ""
            shared["result_callback"](None)

    for control in (mode, substrate, count, radius):
        control.observe(clear, names="value")
    return w.VBox([
        w.HTML("<b>3D approach</b> · Load an example or enter one SMILES with full stereochemistry. "
               "Compare geometry, not reaction rates. Model comparison needs O=CH–CH(OR)–alkyl."),
        line(example, load), mode, substrate, shared["structure_picker"](substrate),
        line(count, radius), line(run, send), output,
    ])
