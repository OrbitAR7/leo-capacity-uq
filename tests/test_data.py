"""Data registry: lookup, size and digest verification, and failure modes."""

from __future__ import annotations

import hashlib

import pytest

import leo_capacity_uq
from leo_capacity_uq import data
from conftest import entry, write_manifest


def test_package_imports():
    assert leo_capacity_uq.__version__ == "0.1.0"


def test_verify_accepts_matching_file(fixture_data):
    root, manifest, _ = fixture_data
    p = data.verify("a.csv", manifest=manifest, root=root)
    assert p == root / "sub" / "a.csv"


def test_sha256_matches_hashlib(fixture_data):
    root, _, payload = fixture_data
    assert data.sha256_file(root / "sub" / "a.csv") == hashlib.sha256(payload).hexdigest()


def test_verify_rejects_changed_content_of_same_size(fixture_data):
    root, manifest, payload = fixture_data
    flipped = bytes([payload[0] ^ 1]) + payload[1:]
    (root / "sub" / "a.csv").write_bytes(flipped)
    with pytest.raises(data.DataError, match="SHA-256"):
        data.verify("a.csv", manifest=manifest, root=root)


def test_verify_rejects_wrong_size(fixture_data):
    root, manifest, payload = fixture_data
    (root / "sub" / "a.csv").write_bytes(payload + b"\n")
    with pytest.raises(data.DataError, match="size"):
        data.verify("a.csv", manifest=manifest, root=root)


def test_verify_rejects_unrecorded_entry(tmp_path):
    root = tmp_path / "data"
    root.mkdir()
    (root / "b.csv").write_bytes(b"x")
    manifest = write_manifest(tmp_path / "m.json", [entry("b.csv", "b.csv", None)])
    with pytest.raises(data.DataError, match="no size or SHA-256"):
        data.verify("b.csv", manifest=manifest, root=root)


def test_missing_file_raises(fixture_data):
    root, manifest, _ = fixture_data
    (root / "sub" / "a.csv").unlink()
    with pytest.raises(FileNotFoundError, match="fetch_data.py"):
        data.path("a.csv", manifest=manifest, root=root)


def test_unknown_name_raises(fixture_data):
    root, manifest, _ = fixture_data
    with pytest.raises(KeyError):
        data.path("nope.csv", manifest=manifest, root=root)


def test_duplicate_names_rejected(tmp_path):
    e = entry("a.csv", "a.csv", b"x")
    manifest = write_manifest(tmp_path / "m.json", [e, dict(e, path="b.csv")])
    with pytest.raises(ValueError, match="duplicate"):
        data.registry(manifest)


def test_data_dir_env_override(monkeypatch, tmp_path):
    monkeypatch.setenv("LEO_CAPACITY_UQ_DATA", str(tmp_path))
    assert data.data_dir() == tmp_path
    monkeypatch.delenv("LEO_CAPACITY_UQ_DATA")
    assert data.data_dir() == data.manifest_path().parent
