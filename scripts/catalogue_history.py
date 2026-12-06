#!/usr/bin/env python3
"""Yearly LEO counts from the public catalogues, breakup events, and checks against published tallies.

Writes
- results/catalogue_yearly.csv: year-end stocks and yearly flows of LEO objects by type, 1957-2025;
- results/breakup_events.csv: debris groups by parent and separation day (all orbits);
- results/catalogue_history.md: the cross-check between CelesTrak SATCAT and GCAT,
  the spot checks against ESA and NASA counts, and the largest LEO breakups.

LEO means perigee >= 0 and apogee <= 2000 km. GCAT counts use separation
dates and GCAT's early-operations orbit; SATCAT counts use launch dates and
the latest orbit. Types: payloads (P), rocket stages (R), and "debris"
(GCAT components C plus debris D; SATCAT DEB and UNK).
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, header  # noqa: E402

from leo_capacity_uq import catalogue as c  # noqa: E402
from leo_capacity_uq import data  # noqa: E402

YEARS = np.arange(1957, 2026)
END = np.array([f"{y}-12-31" for y in YEARS], dtype="datetime64[D]")
GCAT_TYPES = {"payload": ["P"], "rocket": ["R"], "debris": ["C", "D"]}
SATCAT_TYPES = {"payload": ["P"], "rocket": ["R"], "debris": ["D", "U"]}

# Published tallies (for comparison only).
ESA_END_2025_LEO = {"payload": 14906, "rocket": 957, "debris": 4714 + 112 + 209 + 3584 + 28 + 505}
ESA_2025_LEO_REENTERED = {"payload": 1112, "rocket": 98, "debris": 355 + 4 + 13 + 212 + 6 + 28}
ESA_2025_LEO_ADDED = {"payload": 4353, "rocket": 286, "debris": 66 + 3 + 4 + 42 + 2 + 15}
ODQN_BOX_2026_08_04 = {"spacecraft": 19154, "rocket bodies and debris": 14900, "total": 34054}


PLURAL = {"payload": "payloads", "rocket": "rocket bodies", "debris": "debris objects"}


def pct(a: float, b: float) -> str:
    return f"{100.0 * (a - b) / b:+.1f}%"


def main() -> int:
    clock = Clock()
    s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
    g = c.load_gcat(data.verify("gcat_satcat.tsv"))
    sl, gl = c.leo_mask(s), c.leo_mask(g)
    s_epoch = c.catalogue_epoch(s)
    g_epoch = c.catalogue_epoch(g)
    out_dir = REPO / "results"
    out_dir.mkdir(exist_ok=True)

    # ---------------------------------------------------------- yearly series
    cols: dict[str, np.ndarray] = {"year": YEARS}
    for name, kinds in GCAT_TYPES.items():
        m = gl & np.isin(g.kind, kinds)
        cols[f"stock_{name}"] = c.on_orbit_counts(g, END, m)
        cols[f"stock_{name}_untracked"] = c.on_orbit_counts(g, END, m & (g.status == "OX"))
        cols[f"created_{name}"], cols[f"ended_{name}"] = c.yearly_flows(g, YEARS, m)
        cols[f"stock_{name}_by_launch_date"] = c.on_orbit_counts(g, END, m, by_launch=True)
    for name, kinds in SATCAT_TYPES.items():
        m = sl & np.isin(s.kind, kinds)
        cols[f"satcat_stock_{name}"] = c.on_orbit_counts(s, END, m)
    with open(out_dir / "catalogue_yearly.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        w.writerows(zip(*cols.values()))

    # ----------------------------------------------------------------- events
    events = c.breakup_events(g, 1)
    with open(out_dir / "breakup_events.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["parent", "date", "fragments", "in_orbit_2026_12", "median_altitude_km", "subtype",
                    "example_piece", "median_catalogue_delay_days"])
        index = {}
        for k in np.flatnonzero((g.kind == "D") & ~np.isnat(g.created)):
            index.setdefault((g.parent[k], g.created[k]), []).append(k)
        delays = {}
        for e in events:
            m = np.array(index[(e.parent, e.date)])
            dl = (g_epoch[m] - e.date).astype("timedelta64[D]").astype(float)
            dl = dl[np.isfinite(dl)]
            delays[(e.parent, e.date)] = float(np.median(dl)) if dl.size else float("nan")
            w.writerow([e.parent, e.date, e.fragments, e.in_orbit, f"{e.median_altitude_km:.0f}", e.subtype,
                        e.pieces, f"{delays[(e.parent, e.date)]:.0f}"])
    leo_events = [e for e in events if e.median_altitude_km <= 2000]

    # --------------------------------------------------------- cross-check
    gi = {n: k for k, n in enumerate(g.number) if n > 0}
    i = np.array([k for k, n in enumerate(s.number) if n in gi])
    j = np.array([gi[n] for n in s.number[i]])
    launch_gap = np.abs((s.launched[i] - g.launched[j]).astype(int))
    both = ~np.isnat(s.ended[i]) & ~np.isnat(g.ended[j]) & (g.status[j] == "R")
    decay_gap = np.abs((s.ended[i][both] - g.ended[j][both]).astype(int))
    kind_table = {}
    for a, b in zip(s.kind[i], g.kind[j]):
        kind_table[(a, b)] = kind_table.get((a, b), 0) + 1

    lines = [
        "# Catalogue history and checks",
        "",
        header("catalogue_history.py", clock),
        "Sources: CelesTrak SATCAT and GCAT snapshots of 4 Dec 2026 (data/MANIFEST.md). LEO: perigee >= 0 and "
        "apogee <= 2000 km. Debris includes mission-related objects (GCAT components).",
        "",
        "## SATCAT against GCAT, object by object",
        "",
        f"- SATCAT objects: {len(s):,}; GCAT main catalogue: {len(g):,} (numbers 1-69999 and objects without a "
        f"US number). Numbers matched: {i.size:,} of {np.sum(s.number < 70000):,} SATCAT numbers below 70000. "
        f"SATCAT numbers from 100000 ({np.sum(s.number >= 100000):,} objects, catalogued from July 2026) are "
        "in a separate GCAT file that was not downloaded; they do not affect counts to the end of 2025 "
        f"except {np.sum((s.number >= 100000) & (s.launched <= np.datetime64('2025-12-31'))):,} objects "
        "launched before 2026 but catalogued later.",
        f"- Launch dates agree exactly for {np.mean(launch_gap == 0):.1%} and within one day for "
        f"{np.mean(launch_gap <= 1):.1%} of matched objects. Most of the rest are payloads released from the "
        "ISS: SATCAT gives the station's 1998 launch date, GCAT the cargo flight.",
        f"- Reentry dates (objects both list as reentered, {both.sum():,}) agree within one day for "
        f"{np.mean(decay_gap <= 1):.1%}, within 30 days for {np.mean(decay_gap <= 30):.1%}.",
        "- Types (rows SATCAT, columns GCAT; P payload, R rocket stage, C component, D debris):",
        "",
        "| SATCAT \\ GCAT | P | R | C | D | other |",
        "|---|---|---|---|---|---|",
    ]
    for a in ("P", "R", "D", "U"):
        row = [kind_table.get((a, b), 0) for b in ("P", "R", "C", "D")]
        other = sum(v for (x, y), v in kind_table.items() if x == a and y not in "PRCD")
        lines.append(f"| {a} | " + " | ".join(f"{v:,}" for v in row) + f" | {other:,} |")
    lines += [
        "",
        "SATCAT files most mission-related objects (GCAT components) as debris; a few hundred objects are "
        "typed differently between payload and debris.",
        "",
        "## Dating by separation instead of launch",
        "",
        "SATCAT's LAUNCH_DATE for a fragment is its parent's launch date, so a history built from it places "
        "debris from later breakups, and payloads deployed later from stations or deployers, in years before "
        "they existed. GCAT's separation dates avoid this. Year-end LEO stocks:",
        "",
        "| Year | Debris, by separation (GCAT) | Debris, by launch (GCAT) | Debris, SATCAT | Payloads, by separation (GCAT) | Payloads, SATCAT | Rocket stages, GCAT | Rocket stages, SATCAT |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for y in (1965, 1975, 1985, 1995, 2000, 2005, 2006, 2008, 2010, 2015, 2020, 2025):
        k = int(np.flatnonzero(YEARS == y)[0])
        lines.append(
            f"| {y} | {cols['stock_debris'][k]:,} | {cols['stock_debris_by_launch_date'][k]:,} | "
            f"{cols['satcat_stock_debris'][k]:,} | {cols['stock_payload'][k]:,} | {cols['satcat_stock_payload'][k]:,} | "
            f"{cols['stock_rocket'][k]:,} | {cols['satcat_stock_rocket'][k]:,} |"
        )
    lines += [
        "",
        "The SATCAT and GCAT columns also differ because SATCAT classifies LEO by the latest orbit and GCAT by "
        "the early-operations orbit.",
        "",
        "## Spot checks against published tallies",
        "",
        "| Quantity | Published | This repository | Difference | Notes |",
        "|---|---|---|---|---|",
    ]
    d25 = np.array(["2025-12-31"], dtype="datetime64[D]")
    known25 = s_epoch <= d25[0]
    for name in ("payload", "rocket"):
        v = c.on_orbit_counts(s, d25, sl & np.isin(s.kind, SATCAT_TYPES[name]) & known25)[0]
        lines.append(f"| LEO {PLURAL[name]} at end 2025 | {ESA_END_2025_LEO[name]:,} (ESA Table 3.1) | {v:,} | "
                     f"{pct(v, ESA_END_2025_LEO[name])} | SATCAT, latest orbit, catalogued by end 2025 |")
    deb_all = c.on_orbit_counts(g, d25, gl & np.isin(g.kind, ["C", "D"]))[0]
    deb_trk = c.on_orbit_counts(g, d25, gl & np.isin(g.kind, ["C", "D"]) & (g.status != "OX"))[0]
    lines.append(f"| LEO debris at end 2025 | {ESA_END_2025_LEO['debris']:,} (ESA Table 3.1, PF+PD+PM+RF+RD+RM) | "
                 f"{deb_trk:,} | {pct(deb_trk, ESA_END_2025_LEO['debris'])} | GCAT, excluding {deb_all - deb_trk:,} "
                 f"objects marked as not tracked recently (with them: {deb_all:,}, "
                 f"{pct(deb_all, ESA_END_2025_LEO['debris'])}) |")
    for name in ("payload", "rocket", "debris"):
        _, ended = c.yearly_flows(s, [2025], sl & np.isin(s.kind, SATCAT_TYPES[name]))
        lines.append(f"| LEO {PLURAL[name]} reentered in 2025 | {ESA_2025_LEO_REENTERED[name]:,} (ESA Table 3.14) | "
                     f"{ended[0]:,} | {pct(ended[0], ESA_2025_LEO_REENTERED[name])} | SATCAT decay dates |")
    for name in ("payload", "rocket"):
        created, _ = c.yearly_flows(s, [2025], sl & np.isin(s.kind, SATCAT_TYPES[name]))
        note = "SATCAT launch dates" if name == "payload" else (
            "not explained; SATCAT lists 148 rocket bodies launched in 2025 in all orbits. A likely cause, "
            "not checked, is that DISCOS includes stages the US network did not catalogue, such as stages "
            "deorbited within their first orbit")
        lines.append(f"| LEO {PLURAL[name]} added in 2025 | {ESA_2025_LEO_ADDED[name]:,} (ESA Table 3.8) | {created[0]:,} | "
                     f"{pct(created[0], ESA_2025_LEO_ADDED[name])} | {note} |")
    d26 = np.array(["2026-08-04"], dtype="datetime64[D]")
    known26 = s_epoch <= d26[0]
    pay = c.on_orbit_counts(s, d26, s.earth_orbit & (s.kind == "P") & known26)[0]
    rest = c.on_orbit_counts(s, d26, s.earth_orbit & (s.kind != "P") & known26)[0]
    for name, v in (("spacecraft", pay), ("rocket bodies and debris", rest), ("total", pay + rest)):
        lines.append(f"| Objects in Earth orbit, 4 Aug 2026: {name} | {ODQN_BOX_2026_08_04[name]:,} (ODQN 30(3), "
                     f"Satellite Box Score) | {v:,} | {pct(v, ODQN_BOX_2026_08_04[name])} | SATCAT, catalogued by that date |")
    lines += [
        "",
        "Catalogue dates are estimated from catalogue numbers, which are assigned in order (see "
        "`catalogue.catalogue_epoch`). ESA's tallies come from DISCOS and classify orbits by the last state of "
        "the year, so exact agreement is not expected.",
        "",
        "## Largest breakups in LEO",
        "",
        f"Debris grouped by parent and separation day ({len(events):,} groups in all orbits; {len(leo_events):,} with "
        f"median fragment altitude at or below 2000 km). Catalogue delay is the median time from breakup to "
        "catalogue entry. Subtypes (GCAT): P propellant-related, B battery, I accidental collision, "
        "W weapons test, Z destruct device, X unknown.",
        "",
        "| Date | Parent | Example piece | Catalogued fragments | In orbit Dec 2026 | Median altitude [km] | Subtype | Median catalogue delay [days] |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for e in leo_events[:25]:
        lines.append(f"| {e.date} | {e.parent} | {e.pieces} | {e.fragments:,} | {e.in_orbit:,} | "
                     f"{e.median_altitude_km:.0f} | {e.subtype} | {delays[(e.parent, e.date)]:.0f} |")
    big = [e for e in leo_events if e.fragments >= 50]
    total_deb = int(np.sum(gl & (g.kind == "D")))
    lines += [
        "",
        f"Groups with at least 50 catalogued fragments: {len(big)}, holding {sum(e.fragments for e in big):,} of the "
        f"{total_deb:,} LEO debris objects GCAT lists (types D only).",
    ]
    (out_dir / "catalogue_history.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print((out_dir / "catalogue_history.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
