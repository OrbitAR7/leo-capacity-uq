"""Shared fixtures: a throwaway manifest and data directory, and the fetch script as a module."""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]


def write_manifest(path: Path, entries: list[dict]) -> Path:
    path.write_text(json.dumps({"files": entries}, indent=2), encoding="utf-8")
    return path


def entry(name: str, rel: str, payload: bytes | None, **extra) -> dict:
    """Manifest entry for ``payload`` (None leaves size and digest unrecorded)."""
    e = {
        "name": name,
        "path": rel,
        "url": f"https://example.invalid/{name}",
        "size": len(payload) if payload is not None else None,
        "sha256": hashlib.sha256(payload).hexdigest() if payload is not None else None,
        "retrieved": "2026-12-04T00:00Z" if payload is not None else None,
        "purpose": "test fixture",
        "provider": "test",
        "terms": "test",
    }
    e.update(extra)
    return e


@pytest.fixture
def fixture_data(tmp_path):
    """A data directory with one recorded file, and its manifest."""
    payload = b"DATE,F10.7_OBS\n1957-10-01,269.3\n"
    root = tmp_path / "data"
    (root / "sub").mkdir(parents=True)
    (root / "sub" / "a.csv").write_bytes(payload)
    manifest = write_manifest(tmp_path / "manifest.json", [entry("a.csv", "sub/a.csv", payload)])
    return root, manifest, payload


@pytest.fixture(scope="session")
def fetch_script():
    """scripts/fetch_data.py imported as a module."""
    spec = importlib.util.spec_from_file_location("fetch_data", REPO / "scripts" / "fetch_data.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
