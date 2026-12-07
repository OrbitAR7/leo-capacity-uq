"""Readers and yearly aggregates for the public satellite catalogues.

Units: dates as numpy datetime64[D] (UTC), altitudes in km above the
equatorial radius, counts in objects.

Two sources are read into one :class:`Catalogue` layout:

- CelesTrak SATCAT (``satcat.csv``; format at celestrak.org/satcat/satcat-format.php).
  Its LAUNCH_DATE for a debris object is the launch date of the parent, not
  the date the debris was created, and its apogee and perigee come from the
  latest element set (for a decayed object, the last one).
- GCAT (McDowell, ``satcat.tsv``; columns at planet4589.org/space/gcat/web/cat/cols.html).
  Its SDate is the separation date, which for fragmentation debris is the
  breakup date, and its orbit is a "canonical" orbit from early operations.

Object kinds use GCAT's first Type letter: P payload, R rocket stage,
C component (fairings, adapters, motors), D debris, U unknown (SATCAT only).
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

__all__ = [
    "Catalogue",
    "Event",
    "LEO_APOGEE_KM",
    "parse_vague_date",
    "load_celestrak",
    "load_gcat",
    "leo_mask",
    "on_orbit_counts",
    "yearly_flows",
    "breakup_events",
    "catalogue_epoch",
]

#: Upper apogee bound of LEO [km]; matches the ESA report's LEO class (hp, ha in [0, 2000] km).
LEO_APOGEE_KM = 2000.0

NAT = np.datetime64("NaT", "D")
_MONTHS = {m: i for i, m in enumerate(
    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], start=1)}
_VAGUE = re.compile(r"^(\d{4})(?:\s+(?:([A-Z][a-z]{2})|Q([1-4]))(?:\s+(\d{1,2})(?:\.\d+)?)?)?(?:\s+\S+)?$")


def parse_vague_date(text: str) -> np.datetime64:
    """Parse a GCAT vague date to a day.

    Supported forms (planet4589.org/space/gcat/web/intro/vague.html):
    "YYYY Mon D [time]", "YYYY Mon", "YYYY Qn", "YYYY", each optionally
    followed by "?" (uncertain) or "s" (scheduled). The result is the stated
    day; a month gives its 15th, a quarter the 15th of its middle month and a
    year 1 July. Empty, "-", "?" and "*" (still active) give NaT, as do
    decades and longer spans.
    """
    s = text.strip().rstrip("?").rstrip() if text else ""
    if s in ("", "-", "*") or re.fullmatch(r"\d{3}0s", s):  # empty, unknown, ongoing, decade
        return NAT
    s = s.rstrip("s").rstrip("?").rstrip()
    m = _VAGUE.match(s)
    if not m:
        return NAT
    year, mon, quarter, day = m.groups()
    if quarter:
        month, d = 3 * int(quarter) - 1, 15
    elif mon:
        if mon not in _MONTHS:
            return NAT
        month, d = _MONTHS[mon], int(day) if day else 15
    else:
        month, d = 7, 1
    return np.datetime64(f"{int(year):04d}-{month:02d}-{d:02d}", "D")


@dataclass(frozen=True)
class Catalogue:
    """Column arrays, one entry per object.

    Attributes
    ----------
    number : ndarray of int
        US catalogue number, or -1 if none. For GCAT, taken from the JCAT
        identifier of the S catalogue.
    piece : ndarray of str
        International designator (e.g. "2007-001A" or "1957 ALP 1").
    name : ndarray of str
        Object name (SATCAT OBJECT_NAME, GCAT Name), e.g. "STARLINK-1007".
    kind : ndarray of str
        "P", "R", "C", "D" or "U".
    subtype : ndarray of str
        GCAT Type byte 4 (e.g. "P" propulsion breakup, "W" weapons test,
        "I" accidental collision); empty for SATCAT.
    launched : ndarray of datetime64[D]
        Launch date of the launch that carried the object (both sources).
    created : ndarray of datetime64[D]
        Date the object came into being as a separate object: the launch date
        for SATCAT, which has nothing better, and the separation date for GCAT.
    ended : ndarray of datetime64[D]
        Decay, landing or docking date; NaT if still in orbit.
    perigee_km, apogee_km : ndarray of float
        Orbit heights; NaN if unknown.
    parent : ndarray of str
        GCAT parent JCAT; empty for SATCAT.
    earth_orbit : ndarray of bool
        Orbit centred on Earth.
    active : ndarray of bool
        Operational according to SATCAT's OPS_STATUS_CODE ("+", "P", "B",
        "S" or "X"); always False for GCAT.
    status : ndarray of str
        GCAT Status (e.g. "O" in orbit, "OX" probably in orbit but not
        tracked recently, "R" reentered) or SATCAT DATA_STATUS_CODE
        ("NEA" no elements available, "NIE" no initial elements, or empty).
    """

    number: NDArray[np.int64]
    piece: NDArray[np.str_]
    name: NDArray[np.str_]
    kind: NDArray[np.str_]
    subtype: NDArray[np.str_]
    launched: NDArray[np.datetime64]
    created: NDArray[np.datetime64]
    ended: NDArray[np.datetime64]
    perigee_km: NDArray[np.float64]
    apogee_km: NDArray[np.float64]
    parent: NDArray[np.str_]
    earth_orbit: NDArray[np.bool_]
    active: NDArray[np.bool_]
    status: NDArray[np.str_]

    def __len__(self) -> int:
        return self.number.size

    def subset(self, mask: NDArray[np.bool_]) -> "Catalogue":
        """Catalogue restricted to the entries where ``mask`` is True."""
        return Catalogue(**{k: getattr(self, k)[mask] for k in self.__dataclass_fields__})


def _float(s: str) -> float:
    s = s.strip().rstrip("?")
    try:
        return float(s)
    except ValueError:
        return float("nan")


def _date(s: str) -> np.datetime64:
    s = s.strip()
    return np.datetime64(s, "D") if s else NAT


_CELESTRAK_KIND = {"PAY": "P", "R/B": "R", "DEB": "D", "UNK": "U"}


def load_celestrak(path: str | Path) -> Catalogue:
    """Read CelesTrak ``satcat.csv``.

    ``created`` is LAUNCH_DATE, which for debris is the parent's launch date.
    """
    cols: dict[str, list] = {k: [] for k in Catalogue.__dataclass_fields__}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            cols["number"].append(int(r["NORAD_CAT_ID"]))
            cols["piece"].append(r["OBJECT_ID"])
            cols["name"].append(r["OBJECT_NAME"].strip())
            cols["kind"].append(_CELESTRAK_KIND.get(r["OBJECT_TYPE"], "U"))
            cols["subtype"].append("")
            cols["launched"].append(_date(r["LAUNCH_DATE"]))
            cols["created"].append(_date(r["LAUNCH_DATE"]))
            cols["ended"].append(_date(r["DECAY_DATE"]))
            cols["perigee_km"].append(_float(r["PERIGEE"]))
            cols["apogee_km"].append(_float(r["APOGEE"]))
            cols["parent"].append("")
            cols["earth_orbit"].append(r["ORBIT_CENTER"] == "EA")
            cols["active"].append(r["OPS_STATUS_CODE"] in ("+", "P", "B", "S", "X"))
            cols["status"].append(r["DATA_STATUS_CODE"])
    return _arrays(cols)


def load_gcat(path: str | Path) -> Catalogue:
    """Read GCAT ``satcat.tsv`` (first phase of each object in the main catalogue).

    ``created`` is SDate (separation date), falling back to LDate when SDate
    is missing; ``ended`` is DDate. Objects without a US catalogue number get
    number -1.
    """
    cols: dict[str, list] = {k: [] for k in Catalogue.__dataclass_fields__}
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        idx = {h.strip(): i for i, h in enumerate(header)}
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            # JCAT numbers of the S catalogue equal US catalogue numbers; the
            # Satcat column reads "NNA" for some of them (e.g. pieces GCAT has
            # not matched to a launch), so the number is taken from JCAT.
            jcat = f[idx["JCAT"]].strip()
            typ = f[idx["Type"]]
            cols["number"].append(int(jcat[1:]) if jcat[:1] == "S" and jcat[1:].isdigit() else -1)
            cols["piece"].append(f[idx["Piece"]].strip())
            cols["name"].append(f[idx["Name"]].strip())
            cols["kind"].append(typ[:1])
            cols["subtype"].append(typ[3:4].strip() if len(typ) > 3 else "")
            launched = parse_vague_date(f[idx["LDate"]])
            created = parse_vague_date(f[idx["SDate"]])
            if np.isnat(created):
                created = launched
            cols["launched"].append(launched)
            cols["created"].append(created)
            cols["ended"].append(parse_vague_date(f[idx["DDate"]]))
            cols["perigee_km"].append(_float(f[idx["Perigee"]]))
            cols["apogee_km"].append(_float(f[idx["Apogee"]]))
            cols["parent"].append(f[idx["Parent"]].strip())
            cols["earth_orbit"].append(f[idx["Primary"]].strip() == "Earth")
            cols["active"].append(False)
            cols["status"].append(f[idx["Status"]].strip())
    return _arrays(cols)


def _arrays(cols: dict[str, list]) -> Catalogue:
    return Catalogue(
        number=np.array(cols["number"], dtype=np.int64),
        piece=np.array(cols["piece"], dtype=str),
        name=np.array(cols["name"], dtype=str),
        kind=np.array(cols["kind"], dtype=str),
        subtype=np.array(cols["subtype"], dtype=str),
        launched=np.array(cols["launched"], dtype="datetime64[D]"),
        created=np.array(cols["created"], dtype="datetime64[D]"),
        ended=np.array(cols["ended"], dtype="datetime64[D]"),
        perigee_km=np.array(cols["perigee_km"], dtype=float),
        apogee_km=np.array(cols["apogee_km"], dtype=float),
        parent=np.array(cols["parent"], dtype=str),
        earth_orbit=np.array(cols["earth_orbit"], dtype=bool),
        active=np.array(cols["active"], dtype=bool),
        status=np.array(cols["status"], dtype=str),
    )


def leo_mask(cat: Catalogue, apogee_max_km: float = LEO_APOGEE_KM) -> NDArray[np.bool_]:
    """Earth-orbiting objects with 0 <= perigee and apogee <= ``apogee_max_km``.

    Uses whichever orbit the source gives (latest for SATCAT, canonical
    early-operations orbit for GCAT). Objects with unknown orbits are excluded.
    """
    with np.errstate(invalid="ignore"):
        return cat.earth_orbit & (cat.perigee_km >= 0) & (cat.apogee_km <= apogee_max_km)


def on_orbit_counts(cat: Catalogue, dates: NDArray[np.datetime64], mask: NDArray[np.bool_] | None = None,
                    *, by_launch: bool = False) -> NDArray[np.int64]:
    """Number of objects in orbit at each date (start <= date < ended).

    The start is ``created`` (default) or, with ``by_launch``, the launch date.
    Objects with an unknown start are not counted.
    """
    sel = np.ones(len(cat), bool) if mask is None else mask
    start = (cat.launched if by_launch else cat.created)[sel]
    known = ~np.isnat(start)
    c = start[known]
    e = cat.ended[sel][known]
    c_sorted = np.sort(c)
    e_sorted = np.sort(e[~np.isnat(e)])
    d = np.asarray(dates, dtype="datetime64[D]")
    born = np.searchsorted(c_sorted, d, side="right")
    gone = np.searchsorted(e_sorted, d, side="right")
    return (born - gone).astype(np.int64)


def yearly_flows(cat: Catalogue, years: NDArray[np.int_], mask: NDArray[np.bool_] | None = None
                 ) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """Objects created and objects ended in each calendar year.

    Returns (created, ended), each of the same length as ``years``.
    """
    sel = np.ones(len(cat), bool) if mask is None else mask
    yc = cat.created[sel].astype("datetime64[Y]").astype(float) + 1970
    ye = cat.ended[sel].astype("datetime64[Y]").astype(float) + 1970
    yrs = np.asarray(years)
    created = np.array([np.sum(yc == y) for y in yrs], dtype=np.int64)
    ended = np.array([np.sum(ye == y) for y in yrs], dtype=np.int64)
    return created, ended


@dataclass(frozen=True)
class Event:
    """A group of debris with the same parent and separation day.

    Attributes
    ----------
    parent : str
        GCAT parent JCAT.
    date : numpy.datetime64
        Separation (breakup) date.
    fragments : int
        Catalogued objects in the group.
    in_orbit : int
        Of these, still in orbit at the catalogue snapshot.
    median_altitude_km : float
        Median canonical mean altitude (perigee + apogee)/2 of the fragments.
    subtype : str
        Most common GCAT debris subtype in the group.
    pieces : str
        Example international designator.
    """

    parent: str
    date: np.datetime64
    fragments: int
    in_orbit: int
    median_altitude_km: float
    subtype: str
    pieces: str


def breakup_events(gcat: Catalogue, min_fragments: int = 1) -> list[Event]:
    """Group GCAT debris (kind "D") by parent and separation day.

    Groups with at least ``min_fragments`` members are returned, largest first.
    A parent that fragments on several days yields several events; debris
    shed one piece at a time is grouped only when pieces share a day.
    """
    sel = (gcat.kind == "D") & ~np.isnat(gcat.created)
    keys: dict[tuple[str, np.datetime64], list[int]] = {}
    for i in np.flatnonzero(sel):
        keys.setdefault((gcat.parent[i], gcat.created[i]), []).append(i)
    out = []
    for (parent, date), members in keys.items():
        if len(members) < min_fragments:
            continue
        m = np.array(members)
        h = 0.5 * (gcat.perigee_km[m] + gcat.apogee_km[m])
        h = h[np.isfinite(h)]
        sub = Counter(gcat.subtype[m]).most_common(1)[0][0]
        out.append(Event(
            parent=parent, date=date, fragments=len(m), in_orbit=int(np.sum(np.isnat(gcat.ended[m]))),
            median_altitude_km=float(np.median(h)) if h.size else float("nan"),
            subtype=sub, pieces=str(gcat.piece[m[0]]),
        ))
    out.sort(key=lambda e: -e.fragments)
    return out


def catalogue_epoch(cat: Catalogue) -> NDArray[np.datetime64]:
    """Approximate date each object entered the US catalogue.

    Catalogue numbers are assigned in order. Payloads and rocket stages are
    catalogued within days of launch, so the date a number was assigned is
    estimated as the latest creation date of any payload or stage with that
    number or a lower one. NaT for objects without a number.
    """
    n = cat.number
    ok = (n > 0) & np.isin(cat.kind, ["P", "R"]) & ~np.isnat(cat.created)
    order = np.argsort(n[ok])
    nums = n[ok][order]
    running = np.maximum.accumulate(cat.created[ok][order].astype("int64"))
    out = np.full(len(cat), NAT)
    has = n > 0
    pos = np.searchsorted(nums, n[has], side="right") - 1
    valid = pos >= 0
    vals = np.full(pos.size, NAT)
    vals[valid] = running[pos[valid]].astype("datetime64[D]")
    out[has] = vals
    return out
