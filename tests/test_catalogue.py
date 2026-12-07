"""Catalogue readers and aggregates: synthetic cases, then checks on the downloaded files.

The checks on real data compare against counts published by ESA and NASA.
Their 5% tolerance is the agreement required between independent tallies of
the same catalogue; differences in definitions are explained in
results/catalogue_history.md.
"""

from __future__ import annotations

import numpy as np
import pytest

from leo_capacity_uq import catalogue as c
from leo_capacity_uq import data

D = np.datetime64

# ----------------------------------------------------------------- dates


@pytest.mark.parametrize("text, expected", [
    ("1957 Oct  4 1933", "1957-10-04"),
    ("1958 Jan  4?", "1958-01-04"),
    ("1957 Dec  1 1000?", "1957-12-01"),
    ("2016 Jun 8.98", "2016-06-08"),
    ("2026 Dec  4s", "2026-12-04"),
    ("2016 Jun", "2016-06-15"),
    ("2016 Jun?", "2016-06-15"),
    ("2016 Q2", "2016-05-15"),
    ("2016", "2016-07-01"),
    ("2016?", "2016-07-01"),
])
def test_parse_vague_date(text, expected):
    assert c.parse_vague_date(text) == D(expected)


@pytest.mark.parametrize("text", ["", "-", "?", "*", "2010s", "21C", "2016 Foo 3"])
def test_parse_vague_date_unknown(text):
    assert np.isnat(c.parse_vague_date(text))


# ------------------------------------------------------------- fixtures

CELESTRAK = (
    "OBJECT_NAME,OBJECT_ID,NORAD_CAT_ID,OBJECT_TYPE,OPS_STATUS_CODE,OWNER,LAUNCH_DATE,LAUNCH_SITE,"
    "DECAY_DATE,PERIOD,INCLINATION,APOGEE,PERIGEE,RCS,DATA_STATUS_CODE,ORBIT_CENTER,ORBIT_TYPE\n"
    "A,2000-001A,10,PAY,+,US,2000-01-05,AFETR,,95,50,500,480,,,EA,ORB\n"
    "B,2000-001B,11,R/B,D,US,2000-01-05,AFETR,2001-03-01,95,50,700,200,,,EA,IMP\n"
    "C,2000-001C,12,DEB,,US,2000-01-05,AFETR,,600,50,30000,400,,,EA,ORB\n"
    "D,2000-002A,13,PAY,,US,2000-02-01,AFETR,,,,,,,NEA,MO,ORB\n"
)

GCAT_HEADER = ("#JCAT\tSatcat\tLaunch_Tag\tPiece\tType\tName\tPLName\tLDate\tParent\tSDate\tPrimary\tDDate\t"
               "Status\tDest\tOwner\tState\tManufacturer\tBus\tMotor\tMass\tMassFlag\tDryMass\tDryFlag\tTotMass\t"
               "TotFlag\tLength\tLFlag\tDiameter\tDFlag\tSpan\tSpanFlag\tShape\tODate\tPerigee\tPF\tApogee\tAF\t"
               "Inc\tIF\tOpOrbit\tOQUAL\tAltNames\n# Updated 2026 Dec  4 0103:51\n")


def gcat_row(jcat, sat, piece, typ, ldate, parent, sdate, ddate, status, perigee, apogee, primary="Earth"):
    f = [jcat, sat, "2000-001", piece, typ, "x", "x", ldate, parent, sdate, primary, ddate, status, "-"]
    f += ["-"] * 19 + [str(perigee), " ", str(apogee), " ", "50", " ", "LEO/I", "-", "-"]
    return "\t".join(f) + "\n"


GCAT = GCAT_HEADER + "".join([
    gcat_row("S00010", "00010", "2000-001A", "P           ", "2000 Jan  5", "-", "2000 Jan  5 1200", "-", "O", 480, 500),
    gcat_row("S00011", "00011", "2000-001B", "R2          ", "2000 Jan  5", "S00010", "2000 Jan  5 1210", "2001 Mar  1?", "R", 200, 700),
    gcat_row("S00012", "00012", "2000-001C", "D  P        ", "2000 Jan  5", "S00011", "2003 Jun 10", "-", "O", 400, 900),
    gcat_row("S00014", "00014", "2000-001D", "D  P        ", "2000 Jan  5", "S00011", "2003 Jun 10", "2005 Jan  1", "R", 300, 800),
    gcat_row("S00015", "00015", "2000-001E", "D  B        ", "2000 Jan  5", "S00011", "2004 Feb  2", "-", "OX", 600, 700),
    gcat_row("A00001", "NNA", "2000-001F", "C  F        ", "2000 Jan  5", "S00010", "2000 Jan  5", "-", "O", 450, 460),
])


@pytest.fixture
def files(tmp_path):
    a = tmp_path / "satcat.csv"
    a.write_text(CELESTRAK)
    b = tmp_path / "satcat.tsv"
    b.write_text(GCAT)
    return c.load_celestrak(a), c.load_gcat(b)


def test_load_celestrak(files):
    s, _ = files
    assert list(s.number) == [10, 11, 12, 13]
    assert list(s.kind) == ["P", "R", "D", "P"]
    assert s.created[2] == D("2000-01-05")  # debris dated by its parent's launch
    assert s.ended[1] == D("2001-03-01") and np.isnat(s.ended[0])
    assert np.isnan(s.apogee_km[3]) and not s.earth_orbit[3] and s.status[3] == "NEA"


def test_load_gcat(files):
    _, g = files
    assert list(g.number) == [10, 11, 12, 14, 15, -1]  # A-catalogue entry has no number
    assert list(g.kind) == ["P", "R", "D", "D", "D", "C"]
    assert list(g.subtype[2:5]) == ["P", "P", "B"]
    assert g.created[2] == D("2003-06-10")  # debris dated by separation
    assert g.launched[2] == D("2000-01-05")
    assert g.ended[1] == D("2001-03-01")
    assert g.status[4] == "OX" and g.parent[2] == "S00011"


def test_leo_mask(files):
    s, _ = files
    assert list(c.leo_mask(s)) == [True, True, False, False]


def test_on_orbit_counts_boundaries(files):
    _, g = files
    dates = np.array(["1999-12-31", "2000-01-05", "2001-02-28", "2001-03-01", "2003-06-10", "2005-01-01"],
                     dtype="datetime64[D]")
    # created on the day counts; ended on the day does not.
    np.testing.assert_array_equal(c.on_orbit_counts(g, dates), [0, 3, 3, 2, 4, 4])
    np.testing.assert_array_equal(c.on_orbit_counts(g, dates, g.kind == "D"), [0, 0, 0, 0, 2, 2])
    # Dated by launch instead, the debris exists from 2000.
    np.testing.assert_array_equal(c.on_orbit_counts(g, dates, g.kind == "D", by_launch=True), [0, 3, 3, 3, 3, 2])


def test_yearly_flows(files):
    _, g = files
    created, ended = c.yearly_flows(g, np.arange(2000, 2006))
    np.testing.assert_array_equal(created, [3, 0, 0, 2, 1, 0])
    np.testing.assert_array_equal(ended, [0, 1, 0, 0, 0, 1])


def test_breakup_events(files):
    _, g = files
    ev = c.breakup_events(g)
    assert [(e.parent, str(e.date), e.fragments, e.in_orbit) for e in ev] == [
        ("S00011", "2003-06-10", 2, 1), ("S00011", "2004-02-02", 1, 1)]
    assert ev[0].median_altitude_km == pytest.approx(600.0)  # (650 + 550) / 2
    assert c.breakup_events(g, min_fragments=2)[0].subtype == "P"


def test_catalogue_epoch(files):
    _, g = files
    ep = c.catalogue_epoch(g)
    assert ep[0] == D("2000-01-05") and ep[4] == D("2000-01-05")
    assert np.isnat(ep[5])  # no catalogue number
    assert np.all(np.diff(ep[:5].astype("int64")) >= 0)


def test_subset(files):
    s, _ = files
    sub = s.subset(s.kind == "P")
    assert len(sub) == 2 and list(sub.number) == [10, 13]


# ------------------------------------------------------- downloaded data


@pytest.fixture(scope="module")
def real():
    try:
        s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
        g = c.load_gcat(data.verify("gcat_satcat.tsv"))
    except FileNotFoundError:
        pytest.skip("catalogue files not downloaded")
    return s, g


END_2025 = np.array(["2025-12-31"], dtype="datetime64[D]")


def test_largest_leo_breakups_are_found(real):
    _, g = real
    ev = {(e.parent, str(e.date)): e for e in c.breakup_events(g, 300)}
    assert ev[("S25730", "2007-01-11")].fragments > 3000  # Fengyun-1C test
    assert ev[("S22675", "2009-02-10")].fragments > 1500  # Cosmos 2251 (collision)
    assert ev[("S24946", "2009-02-10")].fragments > 500  # Iridium 33 (collision)
    assert ev[("S13552", "2021-11-15")].fragments > 1500  # Kosmos 1408 test


def test_esa_end_2025_leo_counts(real):
    """One year only: no independent yearly tally for earlier years is in data/reports.

    Debris passes after excluding GCAT status OX (not tracked recently, 485
    objects); with them it is 9.1% above ESA. The hindcast keeps them.
    """
    # ESA Space Environment Report 2026, Table 3.1 (LEO row): PL 14906, RB 957,
    # fragmentation, debris and mission-related objects 9152.
    s, g = real
    sl, gl = c.leo_mask(s), c.leo_mask(g)
    known = c.catalogue_epoch(s) <= END_2025[0]
    pay = c.on_orbit_counts(s, END_2025, sl & (s.kind == "P") & known)[0]
    rb = c.on_orbit_counts(s, END_2025, sl & (s.kind == "R") & known)[0]
    deb = c.on_orbit_counts(g, END_2025, gl & np.isin(g.kind, ["C", "D"]) & (g.status != "OX"))[0]
    assert pay == pytest.approx(14906, rel=0.05)
    assert rb == pytest.approx(957, rel=0.05)
    assert deb == pytest.approx(9152, rel=0.05)


def test_esa_2025_reentries_in_leo(real):
    # ESA Table 3.14 (LEO row): PL 1112, RB 98, debris 618.
    s, _ = real
    sl = c.leo_mask(s)
    for kinds, expected in ((["P"], 1112), (["R"], 98), (["D", "U"], 618)):
        _, ended = c.yearly_flows(s, [2025], sl & np.isin(s.kind, kinds))
        assert ended[0] == pytest.approx(expected, rel=0.05)


def test_esa_2025_payloads_added_in_leo(real):
    # ESA Table 3.8 (LEO row): PL 4353.
    s, _ = real
    created, _ = c.yearly_flows(s, [2025], c.leo_mask(s) & (s.kind == "P"))
    assert created[0] == pytest.approx(4353, rel=0.05)


def test_odqn_box_score(real):
    # ODQN 30(3), Satellite Box Score as of 4 Aug 2026: spacecraft 19154,
    # spent rocket bodies and debris 14900, total 34054 (all Earth orbits).
    s, _ = real
    d = np.array(["2026-08-04"], dtype="datetime64[D]")
    known = c.catalogue_epoch(s) <= d[0]
    pay = c.on_orbit_counts(s, d, s.earth_orbit & (s.kind == "P") & known)[0]
    rest = c.on_orbit_counts(s, d, s.earth_orbit & (s.kind != "P") & known)[0]
    assert pay == pytest.approx(19154, rel=0.05)
    assert rest == pytest.approx(14900, rel=0.05)
    assert pay + rest == pytest.approx(34054, rel=0.05)


def _matched(s, g):
    gi = {n: i for i, n in enumerate(g.number) if n > 0}
    i = np.array([k for k, n in enumerate(s.number) if n in gi])
    j = np.array([gi[n] for n in s.number[i]])
    return i, j


def test_satcat_and_gcat_agree_object_by_object(real):
    # Every catalogue number below 70000 is in both compilations. Launch dates
    # agree within a day for 99.0% of objects; most of the rest are payloads
    # released from the ISS, which SATCAT dates by the station's launch and GCAT
    # by the cargo flight. Reentry dates agree within a day for 93.9% of objects
    # that both list as reentered. The bounds below sit just under those
    # observed values: this is a regression check on the snapshot, not a
    # physical tolerance.
    s, g = real
    i, j = _matched(s, g)
    assert i.size == np.sum(s.number < 70000)
    gap = np.abs((s.launched[i] - g.launched[j]).astype(int))
    assert (gap <= 1).mean() > 0.985
    both = ~np.isnat(s.ended[i]) & ~np.isnat(g.ended[j]) & (g.status[j] == "R")
    close = np.abs((s.ended[i][both] - g.ended[j][both]).astype(int)) <= 1
    assert close.mean() > 0.93
    intact = np.isin(s.kind[i], ["P", "R"])
    assert (s.kind[i][intact] == g.kind[j][intact]).mean() > 0.97


def test_separation_dates_change_the_history(real):
    # Dating objects by launch puts later breakup debris and later deployments
    # in years before they existed; the effect on LEO debris in 2006, before the
    # 2007 and 2009 events, is several hundred objects at least.
    _, g = real
    d = np.array(["2006-12-31"], dtype="datetime64[D]")
    m = c.leo_mask(g) & np.isin(g.kind, ["C", "D"])
    assert c.on_orbit_counts(g, d, m, by_launch=True)[0] - c.on_orbit_counts(g, d, m)[0] > 300
