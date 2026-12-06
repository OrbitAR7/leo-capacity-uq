#!/usr/bin/env python3
"""Download and verify the external data files listed in data/manifest.json.

Standard library only. Modes:

  fetch_data.py                   download every missing file
  fetch_data.py --record          also write size, SHA-256 and retrieval time of a
                                  newly downloaded file whose manifest digest is empty
  fetch_data.py --verify          check size and SHA-256 of every present file
  fetch_data.py --write-markdown  regenerate data/MANIFEST.md from the manifest

The catalogue and space-weather files are replaced by their providers at the
same URL. Once a snapshot is recorded, a new download from that URL will not
match it; the script then deletes the download and reports the mismatch rather
than replacing the recorded snapshot.

Following the CelesTrak usage policy, requests ask for gzip transfer, each
file is downloaded at most once per run, and the script stops all further
requests after any non-200 response.

The data directory is $LEO_CAPACITY_UQ_DATA if set, otherwise <repo>/data.
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import os
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MANIFEST = REPO / "data" / "manifest.json"
MARKDOWN = REPO / "data" / "MANIFEST.md"
CHUNK = 1 << 20
USER_AGENT = "leo-capacity-uq-fetch"


class StopRequests(RuntimeError):
    """A provider returned a non-200 response; no further requests are made."""


def data_dir() -> Path:
    env = os.environ.get("LEO_CAPACITY_UQ_DATA")
    return Path(env) if env else REPO / "data"


def load_manifest(path: Path = MANIFEST) -> dict:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def save_manifest(manifest: dict, path: Path = MANIFEST) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=False)
        fh.write("\n")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def check_file(entry: dict, path: Path) -> str | None:
    """Return None if ``path`` matches the recorded snapshot, else a message.

    An entry with no recorded size or digest yields a message too, so that an
    unrecorded file is never reported as verified.
    """
    if entry["size"] is None or entry["sha256"] is None:
        return "no size or SHA-256 recorded in the manifest"
    size = path.stat().st_size
    if size != entry["size"]:
        return f"size {size}, manifest says {entry['size']}"
    digest = sha256_file(path)
    if digest != entry["sha256"]:
        return f"sha256 {digest}, manifest says {entry['sha256']}"
    return None


def record(entry: dict, path: Path, retrieved: str) -> None:
    entry["sha256"] = sha256_file(path)
    entry["size"] = path.stat().st_size
    entry["retrieved"] = retrieved


def download(url: str, part: Path) -> None:
    """Stream ``url`` into ``part``, decompressing a gzip transfer encoding.

    Raises StopRequests on any non-200 response.
    """
    part.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(
        url, headers={"User-Agent": USER_AGENT, "Accept-Encoding": "gzip"}
    )
    try:
        resp = urllib.request.urlopen(req, timeout=120)
    except urllib.error.HTTPError as exc:
        raise StopRequests(f"HTTP {exc.code} from {url}") from exc
    with resp:
        if resp.status != 200:
            raise StopRequests(f"HTTP {resp.status} from {url}")
        stream = resp
        if resp.headers.get("Content-Encoding", "").lower() == "gzip":
            stream = gzip.GzipFile(fileobj=resp)
        with open(part, "wb") as out:
            shutil.copyfileobj(stream, out, CHUNK)


def markdown_table(manifest: dict) -> str:
    lines = [
        "# Data manifest",
        "",
        "External files used by this repository. They are not committed. "
        "`python scripts/fetch_data.py` downloads the missing ones, and "
        "`python scripts/fetch_data.py --verify` checks the size and SHA-256 of every file "
        "present against `data/manifest.json`. Set `LEO_CAPACITY_UQ_DATA` to use another data "
        "directory.",
        "",
        "| Name | URL | Size (bytes) | SHA-256 | Retrieved (UTC) | Purpose |",
        "|---|---|---|---|---|---|",
    ]
    for e in manifest["files"]:
        sha = f"`{e['sha256']}`" if e["sha256"] else "pending"
        size = f"{e['size']:,}" if e["size"] is not None else "pending"
        got = e["retrieved"] or "pending"
        lines.append(f"| `{e['name']}` | <{e['url']}> | {size} | {sha} | {got} | {e['purpose']} |")
    lines += ["", "## Providers, terms and citations", ""]
    for e in manifest["files"]:
        cite = f" Requested citation: {e['citation']}." if e.get("citation") else ""
        lines.append(f"- `{e['name']}`: {e['provider']}. {e['terms']}{cite}")
    lines += [
        "",
        "## Snapshots",
        "",
        "The catalogue and space-weather files, and the ESA report, are replaced at the same URL "
        "when their providers update them (the catalogues daily, the space-weather file every few "
        "hours, the report yearly). The sizes and digests above pin the snapshot this "
        "repository was run on, so a new download will not verify. The script then deletes the "
        "new download and reports the mismatch instead of overwriting the recorded snapshot. "
        "Results are reproducible only with the recorded snapshot.",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--verify", action="store_true", help="verify every present file")
    ap.add_argument("--strict", action="store_true", help="with --verify, treat missing files as errors")
    ap.add_argument("--record", action="store_true", help="record digests of newly downloaded files")
    ap.add_argument("--write-markdown", action="store_true", help="regenerate data/MANIFEST.md")
    ap.add_argument("--manifest", type=Path, default=MANIFEST, help=argparse.SUPPRESS)
    ap.add_argument("--root", type=Path, default=None, help=argparse.SUPPRESS)
    args = ap.parse_args(argv)

    manifest = load_manifest(args.manifest)
    root = args.root if args.root is not None else data_dir()
    entries = manifest["files"]

    if args.write_markdown:
        out = args.manifest.with_name("MANIFEST.md")
        out.write_text(markdown_table(manifest), encoding="utf-8")
        print(f"wrote {out}")
        return 0

    if args.verify:
        n_ok = n_missing = n_bad = 0
        for e in entries:
            p = root / e["path"]
            if not p.is_file():
                print(f"MISSING {e['name']}")
                n_missing += 1
                continue
            msg = check_file(e, p)
            if msg:
                print(f"FAIL    {e['name']}: {msg}")
                n_bad += 1
            else:
                print(f"ok      {e['name']}")
                n_ok += 1
        print(f"{n_ok} ok, {n_missing} missing, {n_bad} failed")
        return 1 if n_bad or (args.strict and n_missing) else 0

    status = 0
    for e in entries:
        dest = root / e["path"]
        if dest.is_file():
            continue
        part = dest.with_name(dest.name + ".part")
        now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
        print(f"downloading {e['url']}")
        try:
            download(e["url"], part)
        except StopRequests as exc:
            part.unlink(missing_ok=True)
            print(f"STOP {e['name']}: {exc}; no further requests made", file=sys.stderr)
            return 1
        except (urllib.error.URLError, OSError) as exc:
            part.unlink(missing_ok=True)
            print(f"FAIL {e['name']}: {exc}", file=sys.stderr)
            status = 1
            continue
        if e["sha256"] is None:
            part.rename(dest)
            print(f"downloaded {e['name']} ({dest.stat().st_size:,} bytes) sha256 {sha256_file(dest)}")
            if args.record:
                record(e, dest, now)
                save_manifest(manifest, args.manifest)
                print(f"recorded {e['name']}")
            continue
        msg = check_file(e, part)
        if msg:
            part.unlink(missing_ok=True)
            print(
                f"FAIL {e['name']}: {msg}; the provider has replaced the recorded snapshot. "
                "Download deleted.",
                file=sys.stderr,
            )
            status = 1
            continue
        part.rename(dest)
        print(f"downloaded {e['name']}, matches the recorded snapshot")
    return status


if __name__ == "__main__":
    sys.exit(main())
