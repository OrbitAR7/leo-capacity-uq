"""Registry of external data files.

``data/manifest.json`` is the single source of truth for the name, location,
source, size and SHA-256 digest of every external file. The files themselves
are not committed; ``scripts/fetch_data.py`` downloads them.

Two of the sources (the CelesTrak and GCAT satellite catalogues) are updated
daily at the same URL. The manifest therefore pins the snapshot that was used,
by size and digest. A later download from the same URL is a different file
and fails verification; that is intended.

Units and frames: none. This module deals only with file names, byte counts
and SHA-256 digests.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path

__all__ = [
    "DataError",
    "DataFile",
    "data_dir",
    "manifest_path",
    "path",
    "registry",
    "sha256_file",
    "verify",
]

_ENV_VAR = "LEO_CAPACITY_UQ_DATA"
_CHUNK = 1 << 20


class DataError(RuntimeError):
    """Raised when a data file does not match its manifest entry."""


@dataclass(frozen=True)
class DataFile:
    """One external file listed in the manifest.

    Attributes
    ----------
    name : str
        File name, unique within the manifest.
    path : str
        Path relative to the data directory, with forward slashes.
    url : str
        Download URL (https).
    size : int or None
        Size in bytes of the recorded snapshot, or None before it is recorded.
    sha256 : str or None
        Hex digest of the recorded snapshot, or None before it is recorded.
    retrieved : str or None
        UTC date and time the snapshot was downloaded, or None.
    purpose : str
        What the file is used for.
    provider : str
        Who publishes the data.
    terms : str
        Licence or usage terms, as stated by the provider.
    citation : str or None
        Citation the provider asks for, or None if none is requested.
    updated_in_place : bool
        True when the provider replaces the file at the same URL, so a new
        download will not match the recorded snapshot.
    """

    name: str
    path: str
    url: str
    size: int | None
    sha256: str | None
    retrieved: str | None
    purpose: str
    provider: str
    terms: str
    citation: str | None = None
    updated_in_place: bool = False


def _repo_data_dir() -> Path:
    # src/leo_capacity_uq/data.py -> <repo>/data (src layout, editable or in-tree)
    return Path(__file__).resolve().parents[2] / "data"


def manifest_path() -> Path:
    """Return the path of ``manifest.json`` in the repository data folder."""
    return _repo_data_dir() / "manifest.json"


def data_dir() -> Path:
    """Return the directory that holds the data files.

    The environment variable ``LEO_CAPACITY_UQ_DATA`` overrides the default,
    ``<repo>/data``.
    """
    env = os.environ.get(_ENV_VAR)
    return Path(env) if env else _repo_data_dir()


def registry(manifest: str | Path | None = None) -> dict[str, DataFile]:
    """Load a manifest and return its entries keyed by file name.

    Parameters
    ----------
    manifest : path-like, optional
        Manifest to read. Default: the repository manifest.

    Raises
    ------
    ValueError
        If two entries share a name.
    """
    src = Path(manifest) if manifest is not None else manifest_path()
    with open(src, encoding="utf-8") as fh:
        entries = json.load(fh)["files"]
    out: dict[str, DataFile] = {}
    for e in entries:
        f = DataFile(**e)
        if f.name in out:
            raise ValueError(f"duplicate manifest entry {f.name!r} in {src}")
        out[f.name] = f
    return out


def _entry(name: str, manifest: str | Path | None) -> DataFile:
    reg = registry(manifest)
    if name not in reg:
        raise KeyError(f"{name!r} is not listed in the manifest")
    return reg[name]


def path(name: str, *, manifest: str | Path | None = None, root: str | Path | None = None) -> Path:
    """Return the local path of a registered data file.

    Parameters
    ----------
    name : str
        Manifest entry name.
    manifest : path-like, optional
        Manifest to read. Default: the repository manifest.
    root : path-like, optional
        Data directory. Default: :func:`data_dir`.

    Raises
    ------
    KeyError
        If ``name`` is not in the manifest.
    FileNotFoundError
        If the file is absent. Run ``scripts/fetch_data.py`` to obtain it.
    """
    base = Path(root) if root is not None else data_dir()
    p = base / _entry(name, manifest).path
    if not p.is_file():
        raise FileNotFoundError(
            f"data file {name!r} not found at {p}; run scripts/fetch_data.py to fetch it"
        )
    return p


def sha256_file(p: str | Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for block in iter(lambda: fh.read(_CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def verify(name: str, *, manifest: str | Path | None = None, root: str | Path | None = None) -> Path:
    """Check a registered file's size and SHA-256 against the manifest.

    Returns the file path when both match.

    Raises
    ------
    FileNotFoundError
        If the file is absent.
    DataError
        If the manifest has no recorded size or digest for the file, or if
        either differs from the file on disk.
    """
    entry = _entry(name, manifest)
    p = path(name, manifest=manifest, root=root)
    if entry.size is None or entry.sha256 is None:
        raise DataError(f"{name}: no size or SHA-256 recorded in the manifest")
    size = p.stat().st_size
    if size != entry.size:
        raise DataError(f"{name}: size {size} bytes, manifest says {entry.size}")
    digest = sha256_file(p)
    if digest != entry.sha256:
        raise DataError(f"{name}: SHA-256 {digest}, manifest says {entry.sha256}")
    return p
