#!/usr/bin/env python3
"""Serve the PHASE HTML interface in a browser, without MATLAB.

Usage (from the PHASE root):
    python3 tools/ui-preview/serve.py [--port 8765]
then open http://127.0.0.1:8765/

The server resolves files the way phase_project.uiRuntime stages them:
    /ui/<module>/<file>       ui/<module>/<file>, else ui/shared/<file>
    /ui/<module>/assets/...   ui/images/...
    /ui/<module>/runtime_logs/<file>   tools/ui-preview/fixtures/<file>
Every HTML page gets bridge.js, which stands in for the MATLAB uihtml
component: it loads the fixture state, calls the page's setup() and shows
the events the page sends to MATLAB. Files are read on each request, so
edits under ui/ appear on reload. Nothing is written to disk.
"""

import argparse
import http.server
import mimetypes
import pathlib
import re
import urllib.parse

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
UI = ROOT / "ui"
MODULES = {"hub", "preprocessing", "stamps", "model"}
BRIDGE_TAG = '<script src="/__preview/bridge.js" data-module="{module}" data-page="{page}"></script>'


def inside(base: pathlib.Path, candidate: pathlib.Path) -> bool:
    """True when CANDIDATE resolves to a file under BASE."""
    try:
        candidate.resolve().relative_to(base.resolve())
    except ValueError:
        return False
    return candidate.is_file()


def resolve(path: str):
    """File served for URL PATH, or None."""
    if path in ("/", "/index.html"):
        return HERE / "shell.html"
    if path.startswith("/__preview/"):
        candidate = HERE / path[len("/__preview/"):]
        return candidate if inside(HERE, candidate) else None
    match = re.fullmatch(r"/ui/([a-z]+)/(.+)", path)
    if not match or match.group(1) not in MODULES:
        return None
    module, rest = match.groups()
    if rest.startswith("assets/"):
        candidates = [(UI / "images", UI / "images" / rest[len("assets/"):])]
    elif rest.startswith("runtime_logs/"):
        candidates = [(HERE / "fixtures", HERE / "fixtures" / rest[len("runtime_logs/"):])]
    else:
        candidates = [(UI / module, UI / module / rest), (UI / "shared", UI / "shared" / rest)]
    for base, candidate in candidates:
        if inside(base, candidate):
            return candidate
    return None


class Handler(http.server.BaseHTTPRequestHandler):
    def do_GET(self):  # noqa: N802 (http.server naming)
        path = urllib.parse.urlsplit(self.path).path
        target = resolve(urllib.parse.unquote(path))
        if target is None:
            self.send_error(404)
            return
        body = target.read_bytes()
        content_type = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        if target.suffix == ".html" and target.parent != HERE:
            module = target.parent.name
            tag = BRIDGE_TAG.format(module=module, page=target.name).encode()
            body = body.replace(b"</body>", tag + b"\n</body>", 1)
        if content_type.startswith("text/") or content_type in ("application/javascript", "application/json"):
            content_type += "; charset=utf-8"
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, format, *args):  # noqa: A002 (http.server signature)
        pass


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    mimetypes.add_type("application/javascript", ".js")
    server = http.server.ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    print(f"PHASE UI preview: http://127.0.0.1:{args.port}/", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
