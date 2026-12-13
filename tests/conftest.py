"""Shared fixtures: a throwaway manifest and data directory, and the fetch script as a module."""

from __future__ import annotations

import os

# The model's matrices are small (108 x 108), so one BLAS thread per process
# is several times faster than a threaded BLAS; tests run one model at a time. Must be set before NumPy is imported.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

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


def load_script(name: str):
    """scripts/<name>.py imported as a module (the scripts directory goes on sys.path for its own imports)."""
    import sys

    scripts = str(REPO / "scripts")
    if scripts not in sys.path:
        sys.path.insert(0, scripts)
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def md_table(path: Path, header_start: str) -> list[list[str]]:
    """Rows of the first markdown table in ``path`` whose header row starts with ``header_start``.

    Each row is a list of stripped cell strings; the header and separator rows are left out.
    """
    lines = path.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("| " + header_start):
            rows = []
            for row in lines[i + 2:]:
                if not row.startswith("|"):
                    break
                rows.append([c.strip() for c in row.strip().strip("|").split("|")])
            return rows
    raise LookupError(f"no table starting with {header_start!r} in {path.name}")


def number(text: str) -> float:
    """A reported number such as '41,431', '1.008e7', '83%' or '-0.00'."""
    return float(text.replace(",", "").replace("%", "").replace("−", "-"))
