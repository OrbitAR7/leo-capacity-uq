"""The repository manifest is complete, consistent with MANIFEST.md, and matches the local files."""

from __future__ import annotations

import re

import pytest

from leo_capacity_uq import data

ENTRIES = data.registry()


def test_manifest_lists_the_sources():
    assert set(ENTRIES) == {
        "celestrak_satcat.csv", "gcat_satcat.tsv", "SW-All.csv",
        "esa_space_environment_report_2026.pdf", "ODQNv30i3.pdf",
    }


@pytest.mark.parametrize("name", sorted(ENTRIES))
def test_entry_is_recorded(name):
    e = ENTRIES[name]
    assert e.url.startswith("https://")
    assert isinstance(e.size, int) and e.size > 0
    assert e.sha256 is not None and re.fullmatch(r"[0-9a-f]{64}", e.sha256)
    assert e.retrieved and re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}Z", e.retrieved)
    assert e.terms and e.provider and e.purpose


def test_paths_unique():
    paths = [e.path for e in ENTRIES.values()]
    assert len(paths) == len(set(paths))


def test_gcat_carries_its_licence_citation():
    e = ENTRIES["gcat_satcat.tsv"]
    assert "CC-BY-4.0" in e.terms
    assert e.citation and "McDowell" in e.citation and "planet4589.org/space/gcat" in e.citation


def test_markdown_in_sync(fetch_script):
    expected = fetch_script.markdown_table(fetch_script.load_manifest())
    assert fetch_script.MARKDOWN.read_text(encoding="utf-8") == expected


@pytest.mark.parametrize("name", sorted(ENTRIES))
def test_local_file_matches_snapshot(name):
    try:
        data.verify(name)
    except FileNotFoundError:
        pytest.skip(f"{name} not downloaded; run scripts/fetch_data.py")
