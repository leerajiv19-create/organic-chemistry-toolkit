"""Portable drawing projects. No file paths, executable code or notebook state."""

from base64 import b64encode
from html import escape
import json

from .naming import _structure_mol
from .planning import _syn_key


def _check_project(data):
    if not isinstance(data, dict) or data.get("format") != "octk-structures-1":
        raise ValueError("Choose an OCTK structure project.")
    library = data.get("structures")
    notes = data.get("notes", "")
    if not isinstance(library, list) or len(library) > 200:
        raise ValueError("Use up to 200 saved structures.")
    if not isinstance(notes, str) or len(notes) > 20000:
        raise ValueError("Use up to 20,000 characters of notes.")

    def canonical(value):
        if not isinstance(value, str) or len(value) > 10000:
            raise ValueError("Expected a structure string of at most 10,000 characters.")
        return _syn_key(_structure_mol(value))

    return dict(format=data["format"], notes=notes, active=canonical(data.get("active")),
                structures=list(dict.fromkeys(map(canonical, library))))


def _project_panel(w, active, saved, load_structure):
    notes = w.Textarea(description="Project notes", layout={"width": "98%"})
    download = w.HTML()
    upload = w.FileUpload(accept=".json,.mol", multiple=False, description="Open file")
    prepare = w.Button(description="Save project", icon="download")
    status = w.HTML()

    def reset(_):
        download.value = status.value = ""

    def save(_):
        reset(None)
        try:
            data = _check_project(dict(format="octk-structures-1", active=active.value,
                                       structures=list(saved.options), notes=notes.value))
            encoded = b64encode(json.dumps(data, ensure_ascii=False).encode()).decode()
            download.value = (f'<a download="structures.json" href="data:application/json;base64,{encoded}">'
                              'Download project (.json)</a>')
        except ValueError as exc:
            status.value = escape(str(exc))

    def restore(change):
        if not change.new:
            return
        file = change.new[0]
        try:
            if len(file["content"]) > 3_000_000:
                raise ValueError("Use a file smaller than 3 MB.")
            raw = bytes(file["content"]).decode("utf-8-sig")
            if file["name"].lower().endswith(".mol"):
                load_structure(_syn_key(_structure_mol(raw)))
                status.value = "Molfile loaded. Check the preview before saving."
            else:
                data = _check_project(json.loads(raw))
                merged = list(dict.fromkeys([*saved.options, *data["structures"]]))
                if len(merged) > 200:
                    raise ValueError("Merged library would exceed 200 structures.")
                load_structure(data["active"])
                saved.options = merged
                notes.value = data["notes"]
                status.value = "Project opened. Saved structures merged."
        except (ValueError, RecursionError, RuntimeError) as exc:
            status.value = "Cannot open file: " + escape(str(exc))
        finally:
            upload.value = ()

    for control, attr in ((notes, "value"), (active, "value"), (saved, "options")):
        control.observe(reset, attr)
    upload.observe(restore, "value")
    prepare.on_click(save)
    panel = w.Accordion(children=[w.VBox([
        w.HTML("Save the active molecule, library and notes. Opening a project replaces the active "
               "molecule and notes, and merges saved structures. A .mol file loads one structure."),
        notes, w.HBox([prepare, upload]), download, status,
    ])], selected_index=None)
    panel.set_title(0, "Structure projects · JSON and Molfile")
    return panel
