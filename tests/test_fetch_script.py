"""scripts/fetch_data.py against a local HTTP server: download, record, snapshot mismatch,
gzip transfer, and stopping after a non-200 response. No external network access."""

from __future__ import annotations

import gzip
import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from conftest import entry, write_manifest

FILES = {"/one.csv": b"a,b\n1,2\n" * 50, "/two.csv": b"c\n3\n"}


class Handler(BaseHTTPRequestHandler):
    requests: list[str] = []

    def do_GET(self):  # noqa: N802 (http.server API)
        Handler.requests.append(self.path)
        body = FILES.get(self.path)
        if body is None:
            self.send_response(404)
            self.end_headers()
            return
        self.send_response(200)
        if "gzip" in self.headers.get("Accept-Encoding", ""):
            body = gzip.compress(body)
            self.send_header("Content-Encoding", "gzip")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args):
        pass


@pytest.fixture
def server():
    Handler.requests = []
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    t = threading.Thread(target=httpd.serve_forever, daemon=True)
    t.start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()
    httpd.server_close()


def _manifest(tmp_path, base, recorded=None):
    recorded = recorded or {}
    entries = []
    for name in ("one.csv", "two.csv"):
        e = entry(name, f"d/{name}", recorded.get(name))
        e["url"] = f"{base}/{name}"
        entries.append(e)
    return write_manifest(tmp_path / "manifest.json", entries)


def test_download_and_record(tmp_path, server, fetch_script):
    manifest = _manifest(tmp_path, server)
    root = tmp_path / "data"
    assert fetch_script.main(["--record", "--manifest", str(manifest), "--root", str(root)]) == 0
    for name in ("one.csv", "two.csv"):
        assert (root / "d" / name).read_bytes() == FILES[f"/{name}"]  # gzip transfer decoded
    rec = {e["name"]: e for e in json.loads(manifest.read_text())["files"]}
    assert rec["one.csv"]["size"] == len(FILES["/one.csv"])
    assert fetch_script.main(["--verify", "--strict", "--manifest", str(manifest), "--root", str(root)]) == 0


def test_existing_files_are_not_requested_again(tmp_path, server, fetch_script):
    manifest = _manifest(tmp_path, server)
    root = tmp_path / "data"
    fetch_script.main(["--record", "--manifest", str(manifest), "--root", str(root)])
    n = len(Handler.requests)
    fetch_script.main(["--manifest", str(manifest), "--root", str(root)])
    assert len(Handler.requests) == n


def test_replaced_snapshot_is_rejected(tmp_path, server, fetch_script):
    manifest = _manifest(tmp_path, server, recorded={"one.csv": b"older snapshot\n", "two.csv": FILES["/two.csv"]})
    root = tmp_path / "data"
    assert fetch_script.main(["--manifest", str(manifest), "--root", str(root)]) == 1
    assert not (root / "d" / "one.csv").exists()
    assert not (root / "d" / "one.csv.part").exists()
    assert (root / "d" / "two.csv").read_bytes() == FILES["/two.csv"]


def test_non_200_stops_all_requests(tmp_path, server, fetch_script):
    entries = [entry("gone.csv", "d/gone.csv", None), entry("one.csv", "d/one.csv", None)]
    entries[0]["url"] = f"{server}/gone.csv"
    entries[1]["url"] = f"{server}/one.csv"
    manifest = write_manifest(tmp_path / "manifest.json", entries)
    root = tmp_path / "data"
    assert fetch_script.main(["--manifest", str(manifest), "--root", str(root)]) == 1
    assert Handler.requests == ["/gone.csv"]
    assert not (root / "d").exists() or not any((root / "d").iterdir())


def test_verify_reports_missing_and_bad(fixture_data, fetch_script, capsys):
    root, manifest, payload = fixture_data
    args = ["--verify", "--manifest", str(manifest), "--root", str(root)]
    assert fetch_script.main(args) == 0
    (root / "sub" / "a.csv").write_bytes(payload[:-1] + b"X")
    assert fetch_script.main(args) == 1
    assert "FAIL" in capsys.readouterr().out
    (root / "sub" / "a.csv").unlink()
    assert fetch_script.main(args) == 0
    assert fetch_script.main(args + ["--strict"]) == 1


def test_unrecorded_entry_never_verifies(tmp_path, fetch_script):
    e = entry("u.csv", "u.csv", None)
    assert fetch_script.check_file(e, tmp_path) == "no size or SHA-256 recorded in the manifest"


def test_write_markdown(tmp_path, fetch_script):
    manifest = write_manifest(tmp_path / "manifest.json", [entry("a.csv", "a.csv", b"x", citation="Cite me")])
    assert fetch_script.main(["--write-markdown", "--manifest", str(manifest)]) == 0
    text = (tmp_path / "MANIFEST.md").read_text()
    assert "`a.csv`" in text and "Requested citation: Cite me." in text
