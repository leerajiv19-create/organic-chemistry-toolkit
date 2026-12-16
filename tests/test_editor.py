from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

import pytest

from organic_chemistry_toolkit import _editor


def test_editor_lifetime_and_asset_scope(tmp_path, monkeypatch):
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
