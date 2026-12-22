"""The numbers quoted in the README and docs/study.md are the ones in the committed result files.

These tests read only files in the repository, so they need no downloaded data
and run no model. Rerunning the model against the same files is in
``test_regression.py``.
"""

from __future__ import annotations

import csv
import re

import numpy as np
import pytest

from conftest import REPO, md_table, number

README = (REPO / "README.md").read_text(encoding="utf-8")
STUDY = (REPO / "docs" / "study.md").read_text(encoding="utf-8")
RESULTS = REPO / "results"
BANDS = ("200-500km", "500-700km", "700-900km", "900-1200km", "1200-2000km", "total")


def _read_csv(name: str) -> list[dict[str, str]]:
    with open(RESULTS / name, newline="") as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope="module")
def total_indices():
    """Total index of log10(1 + N) with its interval, keyed by (output, input)."""
    return {(r["output"], r["input"]): (float(r["ST"]), float(r["ST_low"]), float(r["ST_high"]))
            for r in _read_csv("sobol_breakup_model.csv")}


def _study_row(label: str) -> list[str]:
    for line in STUDY.splitlines():
        if line.startswith(f"| {label} |"):
            return [c.strip() for c in line.strip().strip("|").split("|")][1:]
    raise LookupError(label)


# Rows of the study page's total-index table, with the inputs each row stands for
# (a row naming two inputs reports the larger index).
FINDING_1_ROWS = {
    "Fragments per breakup": ("fragment_scale",),
    "Explosion rate of derelicts": ("explosion_rate",),
    "Fragment ballistic coefficient": ("ballistic_N",),
    "Mean atmospheric density": ("density_scale",),
    "Derelict ballistic coefficient": ("ballistic_D",),
    "Disposal, other satellites": ("disposal_other",),
    "Disposal, constellation satellites": ("disposal_constellation",),
    "Collision-avoidance failure (either)": ("alpha_active", "alpha_active_pair"),
    "Lifetime, solar-cycle amplitude": ("lifetime", "solar_amplitude"),
}


@pytest.mark.parametrize("label", FINDING_1_ROWS)
def test_total_index_table(label, total_indices):
    cells = _study_row(label)
    assert len(cells) == len(BANDS)
    for band, cell in zip(BANDS, cells):
        st = max(total_indices[(f"log10N_{band}_100yr", name)][0] for name in FINDING_1_ROWS[label])
        assert cell == f"{st:.2f}", (label, band)


def test_headline_indices(total_indices):
    for name, text in (("fragment_scale", "total index is {} (95% interval {}-{})"),
                       ("explosion_rate", "second at {} ({}-{})")):
        st, lo, hi = total_indices[("log10N_total_100yr", name)]
        assert text.format(f"{st:.2f}", f"{lo:.2f}", f"{hi:.2f}") in STUDY
    for name, text in (("fragment_scale", "total index is {} (95% interval {}-{})"),
                       ("explosion_rate", "explosion rate at {} ({}-{})")):
        st, lo, hi = total_indices[("log10N_total_100yr", name)]
        assert text.format(f"{st:.2f}", f"{lo:.2f}", f"{hi:.2f}") in README
    for band in ("200-500km", "500-700km"):
        of_band = {name: v[0] for (output, name), v in total_indices.items() if output == f"log10N_{band}_100yr"}
        assert max(of_band, key=of_band.get) in ("ballistic_N", "ballistic_D", "density_scale"), band
    assert "Drag inputs lead below 700 km" in README
    runs = re.search(r"([\d,]+) runs", (RESULTS / "sobol_breakup_model.md").read_text(encoding="utf-8")).group(1)
    assert f"come from {runs} model runs" in README


def _thousands(x: float) -> str:
    return f"{round(x, -3):,.0f}"


def test_spread_of_projection():
    rows = {r[0]: [number(c) for c in r[1:]] for r in md_table(RESULTS / "sobol_breakup_model.md", "Output | 5%")}
    for horizon, key in (("100 years", "N_total_100yr"), ("200 years", "N_total_200yr")):
        lo, med, hi = rows[key]
        assert f"| {horizon} | {_thousands(med)} | {_thousands(lo)}-{_thousands(hi)} |" in STUDY
    lo, med, hi = rows["doubling_time_yr"]
    assert f"double is {med:.0f} years (5-95%: {lo:.0f}-{hi:.0f} years)" in STUDY


def test_hindcast_coverage_matches_its_band():
    rows = _read_csv("hindcast_prior.csv")
    year = np.array([int(r["year"]) for r in rows])
    obs = np.array([float(r["observed_debris"]) for r in rows])
    lo = np.array([float(r["model_debris_p05"]) for r in rows])
    hi = np.array([float(r["model_debris_p95"]) for r in rows])
    # The file rounds the band to 0.1, so a year within 0.05 of an edge may go either way.
    surely_in = (obs >= lo + 0.05) & (obs <= hi - 0.05)
    maybe_in = (obs >= lo - 0.05) & (obs <= hi + 0.05)
    table = {r[0]: r for r in md_table(RESULTS / "hindcast_prior.md", "Period | Intact")}
    periods = {"1957-1980 (24 years)": (1957, 1980), "1981-2000 (20 years)": (1981, 2000),
               "2001-2010 (10 years)": (2001, 2010), "2011-2025 (15 years)": (2011, 2025)}
    for label, (a, b) in periods.items():
        sel = (year >= a) & (year <= b)
        reported = number(table[label][2])
        assert round(100 * surely_in[sel].mean()) <= reported <= round(100 * maybe_in[sel].mean()), label
    assert f"{table['1957-1980 (24 years)'][2]} of years before 1981" in STUDY
    assert f"{table['1981-2000 (20 years)'][2]} in 1981-2000" in STUDY
    assert table["2001-2010 (10 years)"][2] == table["2011-2025 (15 years)"][2] == "0%"

    last = rows[-1]
    assert last["year"] == "2025"
    band = f"{round(float(last['model_debris_p05']), -2):,.0f}-{round(float(last['model_debris_p95']), -2):,.0f}"
    assert f"in 2025 it is {band} against {int(float(last['observed_debris'])):,} catalogued" in STUDY


def test_mocat3_ratios():
    rows = {r[0]: r for r in md_table(RESULTS / "mocat3_comparison.md", "chi_bar")}
    sats = [number(rows[k][3]) for k in ("1%", "2%", "4%", "7%", "20%")]
    assert f"satellite capacity is {min(sats):.2f}-{max(sats):.2f} of theirs" in STUDY
    debris = [rows[k][6] for k in ("1%", "7%", "20%")]
    assert f"debris is {debris[0]}, {debris[1]} and {debris[2]} times theirs" in STUDY
    assert f"(ratios {rows['35%'][3]} and {rows['50%'][3]})" in STUDY
    shortfall = round(100 * (1 - min(sats)), -1)
    factor = max(max(number(d), 1 / number(d)) for d in debris)
    assert f"within about {shortfall:.0f}% of theirs and debris within a factor of {factor:.1f}" in README
    assert f"only {rows['35%'][3]} and {rows['50%'][3]} of theirs" in README
    collisions = {r[0]: r for r in md_table(RESULTS / "mocat3_comparison.md", "Quantity | Paper")}[
        "Lowest-shell collisions [/yr], excluding disabling events"]
    assert f"differ by a factor of {number(collisions[1]) / number(collisions[2]):.0f}" in README
    ours, paper = number(rows["7%"][1]), number(rows["7%"][2])
    assert f"({ours / 1e7:.2f}×10⁷ against {paper / 1e7:.2f}×10⁷ at 7%)" in STUDY


def test_rule_comparison_ratios():
    rows = {r[0]: [number(c) for c in r[1:]] for r in md_table(RESULTS / "rule_comparison.md", "Output | Mid-range")}

    def pct(x):
        v = round(100 * (x - 1))
        return f"{v:+d}%" if v else "0%"

    for key, text in (("N_total_100yr", "{} at 100 years (5-95%: {} to {})"),
                      ("N_total_200yr", "{} at 200 years ({} to {})")):
        lo, med, hi = rows[key][2:]
        assert text.format(pct(med), pct(lo).replace("-", "\u2212"), pct(hi)) in STUDY


def test_catalogue_history_of_2000():
    row = next(r for r in _read_csv("catalogue_yearly.csv") if r["year"] == "2000")
    by_launch, by_separation = int(row["stock_debris_by_launch_date"]), int(row["stock_debris"])
    assert f"gives {by_launch:,} LEO debris objects at the end of 2000, against {by_separation:,}" in STUDY


# Calibration and the sensitivity study with fitted inputs (Findings 5 and 6)

def test_calibration_table():
    post = {r["input"]: r for r in _read_csv("calibration_posterior.csv")}

    def g3(x):
        return f"{float(x):.3g}"

    for label, name in (("Fragment ballistic coefficient [m²/kg]", "ballistic_N"),
                        ("Density response to F10.7, exponent k", "f107_exponent"),
                        ("Derelict ballistic coefficient [m²/kg]", "ballistic_D"),
                        ("Mean atmospheric density, scale", "density_scale")):
        r = post[name]
        cells = _study_row(label)
        assert cells[1] == f"{g3(r['p50'])} ({g3(r['p05'])}-{g3(r['p95'])})", label
        assert cells[2] == f"{float(r['variance_ratio']):.2f}", label
    for label, name in (("Explosion rate, small breakups [1/yr]", "explosion_rate"),
                        ("Fragments per breakup, multiplier", "fragment_scale")):
        assert _study_row(label)[2] == f"{float(post[name]['variance_ratio']):.2f}", label
    policy = [float(post[n]["variance_ratio"]) for n in
              ("lifetime", "disposal_historical", "disposal_recent", "alpha_active", "alpha_active_pair")]
    assert _study_row("Disposal, operational lifetime, collision avoidance")[2] == f"{min(policy):.2f}-{max(policy):.2f}"
    assert f"posterior variance {min(float(post[n]['variance_ratio']) for n in ('explosion_rate', 'fragment_scale')):.2f}-{max(policy):.2f}" in STUDY
    assert f"largest split R-hat {max(float(r['rhat']) for r in post.values()):.3f}" in STUDY
    assert f"smallest effective sample size {min(int(r['ess']) for r in post.values())}" in STUDY
    least = min(float(post[n]["variance_ratio"]) for n in ("explosion_rate", "fragment_scale"))
    assert f"keep {100 * least:.0f}-{100 * max(policy):.0f}% of their prior variance" in README


def test_calibration_products():
    rows = {r[0]: r for r in md_table(RESULTS / "calibration.md", "Product | Prior")}
    med, lo, hi = (float(x) for x in rows["B_N x density [m^2/kg]"][2].replace("[", "").replace("]", "").replace(",", "").split())
    assert f"is {med:.2f} m²/kg ({lo:.2f}-{hi:.2f})" in STUDY
    assert f"is {med:.2f} m²/kg (90%: {lo:.2f}-{hi:.2f})" in README
    assert f"against {float(rows['B_N x density [m^2/kg]'][1].split()[0]):.3f} at the prior median" in STUDY
    corr = number(rows["explosion rate x fragments per breakup [1/yr]"][4])
    assert f"correlated at {corr:.2f}".replace("-", "−") in STUDY


def test_held_out_debris_2025():
    last = _read_csv("hindcast_posterior.csv")[-1]
    assert last["year"] == "2025"

    def h(key):
        return f"{round(float(last[key]), -2):,.0f}"

    text = (f"{h('posterior_debris_p50')} (90%: {h('posterior_debris_p05')}-{h('posterior_debris_p95')}) "
            f"against {int(last['observed_debris']):,} catalogued")
    assert text in STUDY
    assert f"before fitting it was {h('prior_debris_p50')}" in STUDY
    assert f"at {h('posterior_debris_p50')} (90%: {h('posterior_debris_p05')}-{h('posterior_debris_p95')})" in README
    assert f"catalogue has {int(last['observed_debris']):,} that stayed" in README
    assert f"before fitting the model gave {h('prior_debris_p50')}" in README
    assert f"{h('posterior_intact_p50')} against {int(last['observed_intact']):,} in 2025" in README

    # Held-out bins inside the 90% predictive interval, after (and before) fitting.
    calibration = (RESULTS / "calibration.md").read_text(encoding="utf-8")

    def inside(series, bins):
        found = re.search(rf"\*\*{series}, held out\*\* \(inside: posterior (\d+)%, prior (\d+)%\)", calibration)
        return tuple(round(int(share) * bins / 100) for share in found.groups())

    words = {1: "one", 2: "two", 3: "three"}
    fragments, fragments_before = inside("Fragment decays", 3)
    assert fragments == 3 and f"all {words[fragments]} 5-year periods ({words[fragments_before]} of three before fitting)" in README
    assert f"rocket-stage decays in {words[inside('Rocket decays', 3)[0]]} of three" in README
    assert f"small-breakup fragments in {inside('Small breakup fragments', 15)[0]} of 15 years" in README


def test_posterior_sensitivity_table():
    st = {(r["case"], r["output"], r["input"]): (float(r["ST"]), float(r["ST_low"]), float(r["ST_high"]))
          for r in _read_csv("sobol_posterior.csv")}

    def cell(case, horizon, name):
        v, lo, hi = st[(case, f"log10N_total_{horizon}yr", name)]
        return f"{v:.2f} ({lo:.2f}-{hi:.2f})"

    for label, name in (("Explosion rate (catalogued fragment production)", "explosion_rate"),
                        ("Disposal of constellation satellites", "disposal_constellation"),
                        ("Disposal of other satellites", "disposal_other"),
                        ("Drag and breakup group", "group")):
        expected = [cell(c, h, name) for h in (100, 200) for c in ("prior", "posterior")]
        assert _study_row(label) == expected, label
    rest = max(st[(c, f"log10N_total_{h}yr", n)][0] for c in ("prior", "posterior") for h in (100, 200)
               for n in ("lifetime", "alpha_active", "alpha_active_pair", "solar_amplitude"))
    assert rest < 0.005

    def leader(case, horizon):
        of_case = {n: v[0] for (c, output, n), v in st.items() if (c, output) == (case, f"log10N_total_{horizon}yr")}
        return max(of_case, key=of_case.get), of_case

    # What the README says leads, with the fitted inputs and over the ranges with the same design.
    first, values = leader("posterior", 100)
    assert first == "explosion_rate" and f"first at 100 years (total index {values[first]:.2f})" in README
    first, values = leader("posterior", 200)
    assert first == "disposal_constellation"
    assert f"large-constellation satellites at 200 years ({values[first]:.2f})" in README
    assert leader("prior", 100)[0] == "explosion_rate"


def test_posterior_spread():
    rows = {r[0]: [number(c) for c in r[1:]] for r in md_table(RESULTS / "sobol_posterior.md", "Output | Prior")}
    for label, key in (("Fragments at 100 years", "N_total_100yr"), ("Fragments at 200 years", "N_total_200yr")):
        p = rows[key]
        expected = [f"{_thousands(p[1])} ({_thousands(p[0])}-{_thousands(p[2])})",
                    f"{_thousands(p[4])} ({_thousands(p[3])}-{_thousands(p[5])})"]
        assert _study_row(label) == expected, label
    p = rows["doubling_time_yr"]
    assert _study_row("Time to double [years]") == [f"{p[1]:.0f} ({p[0]:.0f}-{p[2]:.0f})",
                                                      f"{p[4]:.0f} ({p[3]:.0f}-{p[5]:.0f})"]
    assert f"falls from {_thousands(rows['N_total_100yr'][1])} to {_thousands(rows['N_total_100yr'][4])} fragments" in STUDY
