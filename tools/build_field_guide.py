"""Regenerate the GitHub field guide from the same definitions as the dashboard and PDF."""

from pathlib import Path

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._dashboard_fields import _fields
from organic_chemistry_toolkit._parameter_help import _instructions, _parameters


def render():
    lines = ["# Dashboard field guide", "", _instructions, "", "## Screens", ""]
    lines.extend(f"- [{label}](#screen-{i})" for i, label in enumerate(_fields))
    lines.extend(["- [Function parameters A–Z](#functions)", ""])
    for i, (label, fields) in enumerate(_fields.items()):
        lines.extend([f'<a id="screen-{i}"></a>', "", f"## {label}", ""])
        for field, definition in fields.items():
            lines.extend([f"**{field}** — {definition}", ""])
    lines.extend(['<a id="functions"></a>', "", "## Function parameters A–Z", "",
                  "Find the function name in **Tool index** to run its editable example.", ""])
    for name in sorted(octk.tool_index().function):
        lines.extend([f"### `{name}`", ""])
        rows = list(_parameters(name, getattr(octk, name)))
        if not rows:
            lines.extend(["No inputs required.", ""])
        for key, status, meaning in rows:
            lines.extend([f"- `{key}` (`{status}`) — {meaning}"])
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


if __name__ == "__main__":
    (Path(__file__).resolve().parents[1] / "DASHBOARD_FIELDS.md").write_text(render(), encoding="utf-8")
