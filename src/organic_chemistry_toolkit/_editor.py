"""Serve the prebuilt drawing editor only for the lifetime of the local kernel."""

import atexit
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock, Thread
from urllib.parse import urlsplit
from zipfile import BadZipFile, ZipFile


_bundle = Path(__file__).with_name("ketcher.zip")
_files = ("index.html", "editor.js", "editor.css")


class _Assets(SimpleHTTPRequestHandler):
    def send_head(self):
        path = urlsplit(self.path).path
        if path == "/":
            path = "/index.html"
        if path not in {"/" + name for name in _files}:
            self.send_error(404)
            return None
        if self.server.bundled:
            with ZipFile(_bundle) as archive:
                item = archive.getinfo("dist" + path)
                stream = archive.open(item)
            self.send_response(200)
            self.send_header("Content-Type", self.guess_type(path))
            self.send_header("Content-Length", str(item.file_size))
            self.end_headers()
            return stream
        self.path = path
        return super().send_head()

    def log_message(self, *args):
        # Jupyter may have already closed the output stream of the drawing cell.
        pass


_lock = Lock()
_server = None


def _editor_origin():
    global _server
    with _lock:
        if _server is None:
            root = Path.home() / "ketcher-dev" / "dist"
            bundled = _bundle.is_file()
            if bundled:
                try:
                    with ZipFile(_bundle) as archive:
                        for asset in _files:
                            archive.getinfo("dist/" + asset)
                except (BadZipFile, KeyError) as exc:
                    raise OSError("Incomplete editor bundle. Reinstall the dashboard package.") from exc
            elif not all((root / asset).is_file() for asset in _files):
                raise FileNotFoundError("Missing Ketcher assets. Reinstall the dashboard package.")

            def serve(*args):
                return _Assets(*args, directory=str(root))

            server = ThreadingHTTPServer(("127.0.0.1", 0), serve)
            server.bundled = bundled
            Thread(target=server.serve_forever, name="octk-editor", daemon=True).start()
            _server = server
        return f"http://127.0.0.1:{_server.server_port}"


@atexit.register
def _stop_editor():
    global _server
    with _lock:
        if _server is not None:
            _server.shutdown()
            _server.server_close()
            _server = None
