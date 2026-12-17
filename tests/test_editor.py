from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

import pytest

from organic_chemistry_toolkit import _editor


def test_editor_lifetime_and_asset_scope(tmp_path, monkeypatch):
    _editor._stop_editor()
    monkeypatch.setattr(_editor, "_bundle", tmp_path / "absent.zip")
    root = tmp_path / "ketcher-dev" / "dist"
    root.mkdir(parents=True)
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    with pytest.raises(FileNotFoundError):
        _editor._editor_origin()
    for asset in ("index.html", "editor.js", "editor.css", "private.txt"):
        (root / asset).write_text(asset)
    try:
        origin = _editor._editor_origin()
        assert origin.startswith("http://127.0.0.1:")
        assert origin == _editor._editor_origin()
        for path in ("/", "/editor.js", "/editor.css"):
            with urlopen(origin + path, timeout=3) as response:
                assert response.read().decode() == (path[1:] or "index.html")
        with pytest.raises(HTTPError) as error:
            urlopen(origin + "/private.txt", timeout=3)
        assert error.value.code == 404
    finally:
        _editor._stop_editor()
    assert _editor._server is None


def test_workspace_serves_packaged_editor_in_clean_home(tmp_path, monkeypatch):
    from organic_chemistry_toolkit import dashboard
    _editor._stop_editor()
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    try:
        ui = dashboard("Workspace")
        tabs = ui.children[1]

        def walk(node):
            yield node
            for child in getattr(node, "children", ()):
                yield from walk(child)

        fields = list(walk(tabs.children[tabs.selected_index]))
        widget = next(x for x in fields if hasattr(x, "origin") and hasattr(x, "revision"))
        for path, marker in (("/", b"Use drawing"), ("/editor.js", b"octk-target"), ("/editor.css", b"color:")):
            with urlopen(widget.origin + path, timeout=10) as response:
                assert marker in response.read()
        widget.smiles = "CCO"
        widget.revision += 1
        assert next(x for x in fields if getattr(x, "description", "") == "Active SMILES").value == "CCO"
        assert not (tmp_path / "ketcher-dev").exists()
    finally:
        _editor._stop_editor()
