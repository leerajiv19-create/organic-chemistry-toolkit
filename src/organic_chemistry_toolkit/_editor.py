"""Serve the prebuilt drawing editor only for the lifetime of the local kernel."""

import atexit
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock, Thread
from urllib.parse import urlsplit


class _Assets(SimpleHTTPRequestHandler):
    def send_head(self):
        path = urlsplit(self.path).path
        if path == "/":
            path = "/index.html"
        if path not in ("/index.html", "/editor.js", "/editor.css"):
            self.send_error(404)
            return None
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
            if not all((root / asset).is_file() for asset in ("index.html", "editor.js", "editor.css")):
                raise FileNotFoundError("Build the local Ketcher editor first.")

            def serve(*args):
                return _Assets(*args, directory=str(root))

            server = ThreadingHTTPServer(("127.0.0.1", 0), serve)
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
