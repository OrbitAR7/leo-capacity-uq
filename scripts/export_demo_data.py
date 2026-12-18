#!/usr/bin/env python3
"""Export what the browser demo needs, and reference runs to test it against.

    python scripts/export_demo_data.py

Writes two files:

- ``demo/src/data/model.json``: the shell grid, the atmosphere table, the
  species constants, the catalogued population at the end of 2025, the
  2021-2025 launch rates and constellation shares per shell, the input ranges
  from ``priors.py``, draws of the drag inputs from the posterior and from
  their ranges, and the catalogue history with the fitted hindcast band.
- ``demo/tests/fixtures/golden.json``: projections computed with this
  package's model for several input settings, with tight solver tolerances.
  The demo's tests compare its own solver against them.

Needs the downloaded catalogues and space-weather file (``fetch_data.py``)
and the calibration chains in ``results/cache/calibration.npz``
(``calibrate_hindcast.py``). The demo itself needs neither.
"""

from __future__ import annotations

import csv
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, git_commit  # noqa: E402
from sobol_posterior import SEED_DRAWS, group_table  # noqa: E402
from sobol_projection import build_setup  # noqa: E402

from leo_capacity_uq import atmosphere, constants, priors, projection, scenario  # noqa: E402
from leo_capacity_uq import catalogue as cat  # noqa: E402
from leo_capacity_uq import data  # noqa: E402
from leo_capacity_uq import model as m  # noqa: E402
from leo_capacity_uq.collisions import N  # noqa: E402

DEMO = REPO / "demo"
N_DRAWS = 64
SEED_PRIOR_DRAWS = 20261218
GOLDEN_RTOL = 1e-10
GOLDEN_ATOL = 1e-6
DRAG = ("ballistic_N", "ballistic_D", "density_scale")


def _inputs_json() -> list[dict]:
    out = []
    for inp in priors.PROJECTION_INPUTS + (priors.MOCAT3_DELTA,):
        out.append({"name": inp.name, "label": inp.label, "low": inp.low, "high": inp.high, "scale": inp.scale,
                    "unit": inp.unit, "nominal": inp.nominal, "source": inp.source})
    return out


def _drag_draws() -> dict:
    """Drag inputs (B_N, B_D, projection density scale): posterior draws and draws over the ranges."""
    # The same table of posterior draws that sobol_posterior.py uses, then a subset.
    full = group_table("posterior", 4096, np.random.default_rng(SEED_DRAWS))
    table = full[:, 1:]
    # The band holds fragments per breakup at its slider value; this is how
    # strongly the posterior ties it to the drag inputs (log scale).
    corr = np.corrcoef(np.log(full).T)[0, 1:]
    rng = np.random.default_rng(SEED_PRIOR_DRAWS)
    pick = rng.choice(table.shape[0], size=N_DRAWS, replace=False)
    ranges = {i.name: i for i in priors.PROJECTION_INPUTS}
    u = rng.uniform(size=(N_DRAWS, len(DRAG)))
    prior = np.column_stack([ranges[name].from_unit(u[:, j]) for j, name in enumerate(DRAG)])
    return {
        "columns": list(DRAG),
        "posterior_median": [float(x) for x in np.median(table, axis=0)],
        "fragment_scale_correlation": [float(x) for x in corr],
        "posterior": table[pick].tolist(),
        "ranges_nominal": [ranges[name].nominal for name in DRAG],
        "ranges": prior.tolist(),
        "note": "posterior: rows of the 4096-row posterior table of sobol_posterior.py (density scale mapped to the "
                "projection's long-run mean); ranges: independent draws over the ranges in priors.py.",
    }


def _history() -> dict:
    with open(REPO / "results" / "catalogue_yearly.csv", newline="") as fh:
        cat = list(csv.DictReader(fh))
    with open(REPO / "results" / "hindcast_posterior.csv", newline="") as fh:
        hind = list(csv.DictReader(fh))
    return {
        "catalogue": {"year": [int(r["year"]) for r in cat],
                      "debris": [int(r["stock_debris"]) for r in cat],
                      "source": "results/catalogue_yearly.csv, stock_debris (GCAT, dated by separation)"},
        "hindcast": {"year": [int(r["year"]) for r in hind],
                     "observed": [int(r["observed_debris"]) for r in hind],
                     "p05": [float(r["posterior_debris_p05"]) for r in hind],
                     "p50": [float(r["posterior_debris_p50"]) for r in hind],
                     "p95": [float(r["posterior_debris_p95"]) for r in hind],
                     "source": "results/hindcast_posterior.csv: debris that stayed in orbit at least a year, "
                               "and the 90% band of the fitted model (fit to 1957-2010, 2011-2025 held out)"},
    }


def _shell_weights(grid, pieces: list[tuple[float, float, float]]) -> list[float]:
    """Weights per shell from (low km, high km, satellites) pieces, spread evenly over the shells whose centre is in range."""
    w = np.zeros(grid.n)
    for lo, hi, n in pieces:
        ks = np.flatnonzero((grid.centers_km >= lo) & (grid.centers_km < hi))
        w[ks] += n / len(ks)
    return (w / w.sum()).tolist()


def launch_presets(grid) -> list[dict]:
    """Launch scenarios offered by the demo, from public authorisations (deployment counted from the start of 2026)."""
    return [
        {"id": "kuiper", "name": "Amazon Leo (Kuiper)", "short": "3,232 at 590-630 km by mid-2029 (FCC, 2024)",
         "n": 3232, "years": 3.5,
         "weights": _shell_weights(grid, [(550, 600, 784), (600, 650, 1292 + 1156)]),
         "source": "FCC DA 24-224 (2024): 3,232 satellites, 784 at 590 km, 1,292 at 610 km and 1,156 at 630 km; "
                   "full service due July 2029. Satellites launched before 2026 are also in the base rate."},
        {"id": "spacex_odc", "name": "SpaceX data centres (1M)",
         "short": "up to 1,000,000 at 500-1,002 km by 2040 (FCC, 25 Nov 2026)",
         "n": 1_000_000, "years": 14.0,
         "weights": _shell_weights(grid, [(500, 1002, 1.0)]),
         "source": "FCC partial grant of 25 November 2026 (reported by Via Satellite and CNBC): up to 1,000,000 "
                   "satellites at 500-1,002 km in six shells, milestones to 2040. Spread evenly over the shells "
                   "in that range, as the split between the six shells is not modelled."},
    ]


def _inclinations(grid) -> dict:
    """Catalogued inclinations of the end-2025 population, by species and shell, in 5-degree bins.

    The same selection and species mapping as ``scenario.initial_population``; inclinations are read from
    the SATCAT file. The browser globe uses them to place each dot on a plausible orbital plane.
    """
    path = data.verify("celestrak_satcat.csv")
    sat = cat.load_celestrak(path)
    incl: dict[int, float] = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                incl[int(r["NORAD_CAT_ID"])] = float(r["INCLINATION"])
            except ValueError:
                pass
    d = np.datetime64("2025-12-31", "D")
    on = (sat.created <= d) & (np.isnat(sat.ended) | (sat.ended > d))
    on &= cat.leo_mask(sat) & (cat.catalogue_epoch(sat) <= d)
    species = np.full(len(sat), -1)
    species[(sat.kind == "P") & sat.active] = 0
    species[((sat.kind == "P") & ~sat.active) | (sat.kind == "R")] = 1
    species[np.isin(sat.kind, ["D", "U", "C"])] = 2
    k = scenario.shell_index(grid, 0.5 * (sat.perigee_km + sat.apogee_km))
    hist = np.zeros((3, grid.n, 36), dtype=int)
    missing = 0
    for j in np.flatnonzero(on & (species >= 0) & (k >= 0)):
        i = incl.get(int(sat.number[j]))
        if i is None:
            missing += 1
            continue
        hist[species[j], k[j], min(int(i // 5), 35)] += 1
    return {"bin_deg": 5, "counts": hist.tolist(), "without_inclination": missing,
            "source": "CelesTrak SATCAT inclinations of the catalogued end-2025 population"}


def _sobol() -> dict:
    """Total Sobol' indices of log10(1 + N) for all fragments, from results/sobol_posterior.csv.

    Case "posterior": the drag and breakup group drawn from the fitted posterior; case "prior": the same
    design with the group drawn from its ranges. Both tie the explosion rate to the catalogued fragment
    production, as the demo does by default.
    """
    out: dict = {"source": "results/sobol_posterior.csv (total indices ST with 95% bootstrap intervals)"}
    with open(REPO / "results" / "sobol_posterior.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    for case in ("prior", "posterior"):
        for h in (100, 200):
            out[f"{case}_{h}"] = [
                {"input": r["input"], "ST": float(r["ST"]), "low": float(r["ST_low"]), "high": float(r["ST_high"])}
                for r in rows if r["case"] == case and r["output"] == f"log10N_total_{h}yr"
            ]
    return out


def model_json(setup: projection.Setup, info: dict) -> dict:
    sp = setup.species
    return {
        "generated_by": "scripts/export_demo_data.py",
        "commit": git_commit(),
        "constants": {"mu_earth_m3_s2": constants.MU_EARTH_M3_S2, "r_earth_km": constants.R_EARTH_KM,
                      "seconds_per_year": constants.SECONDS_PER_YEAR},
        "atmosphere": {"base_altitude_km": atmosphere.BASE_ALTITUDE_KM.tolist(),
                       "nominal_density": atmosphere.NOMINAL_DENSITY.tolist(),
                       "scale_height_km": atmosphere.SCALE_HEIGHT_KM.tolist()},
        "species": {"mass_kg": list(sp.mass_kg), "radius_m": list(sp.radius_m), "drag_free": list(sp.drag_free),
                    "v_rel_km_s": 10.0, "min_fragment_length_m": 0.1, "explosion_scale": 1.0},
        "edges_km": setup.grid.edges_km.tolist(),
        "bands_km": [list(b) for b in projection.BANDS_KM],
        "start_year": 2026,
        "x0": setup.x0.tolist(),
        "launch_S": setup.launch_S.tolist(),
        "launch_D": setup.launch_D.tolist(),
        "constellation_share": setup.constellation_share.tolist(),
        "constellation_launch_share": info["constellation_launch_share"],
        "runaway_cap": setup.runaway_cap,
        "years": setup.years,
        "inputs": _inputs_json(),
        "drag_draws": _drag_draws(),
        "history": _history(),
        "sobol": _sobol(),
        "inclinations": _inclinations(setup.grid),
        "launch_presets": launch_presets(setup.grid),
    }


def fleet(preset: dict) -> projection.AddedFleet:
    return projection.AddedFleet(n=preset["n"], weights=np.array(preset["weights"]), years=preset["years"])


def reference_run(setup: projection.Setup, v: dict[str, float]) -> dict:
    """Yearly projection with this package's model, as in projection.run but with tight tolerances."""
    mod = m.SourceSinkModel(projection.parameters(setup, v))
    n_state = mod.n_state

    def cap(t, y):
        return np.sum(y[:n_state]) - setup.runaway_cap

    cap.terminal = True
    sol = solve_ivp(mod.rhs, (0.0, setup.years), setup.x0.ravel(), method="Radau", jac=mod.jacobian,
                    t_eval=np.arange(0.0, setup.years + 0.5, 1.0), rtol=GOLDEN_RTOL, atol=GOLDEN_ATOL, events=cap)
    if sol.status == -1:
        raise m.SimulationError(sol.message)
    x = sol.y.T.reshape(-1, 3, setup.grid.n)
    c = setup.grid.centers_km
    bands = [x[:, N, (c >= lo) & (c < hi)].sum(axis=1) for lo, hi in projection.BANDS_KM]
    i100 = int(np.searchsorted(sol.t, 100.0))
    return {
        "t": sol.t.tolist(),
        "totals": x.sum(axis=2).T.tolist(),  # (3, n_t): S, D, N
        "fragments_by_band": [b.tolist() for b in bands],
        "fragments_by_shell_100yr": x[i100, N].tolist() if i100 < len(sol.t) else None,
        "runaway": bool(sol.status == 1),
        "runaway_time": float(sol.t_events[0][0]) if sol.status == 1 else None,
        "study_outputs": projection.run(setup, v)[0].tolist(),
    }


def golden_cases(drag: dict) -> list[tuple[str, str, dict[str, float]]]:
    nominal = {i.name: i.nominal for i in priors.PROJECTION_INPUTS}
    nominal["delta"] = priors.MOCAT3_DELTA.nominal
    fitted = dict(zip(DRAG, drag["posterior_median"]))
    low_drag = {"ballistic_N": 0.02, "ballistic_D": 0.005, "density_scale": 0.5}
    high_drag = {"ballistic_N": 0.2, "ballistic_D": 0.04, "density_scale": 2.0}
    bad = {"fragment_scale": 2.0, "explosion_rate": 6e-4, "disposal_constellation": 0.85, "disposal_other": 0.5,
           "alpha_active": 0.5, "alpha_active_pair": 1e-2}
    good = {"fragment_scale": 0.5, "explosion_rate": 2e-4, "disposal_constellation": 0.99, "disposal_other": 0.99,
            "alpha_active": 0.02, "alpha_active_pair": 1e-4}
    tied = {**nominal, **fitted}
    tied["explosion_rate"] = nominal["explosion_rate"] / tied["fragment_scale"]
    return [
        ("mid-range inputs", "breakup_model", nominal),
        ("mid-range inputs", "mocat3", nominal),
        ("fitted drag, explosions tied to the catalogue", "breakup_model", tied),
        ("fitted drag, explosions tied to the catalogue", "mocat3", tied),
        ("low drag, high breakup and low disposal", "breakup_model", {**nominal, **low_drag, **bad}),
        ("low drag, high breakup and low disposal", "mocat3", {**nominal, **low_drag, **bad, "delta": 20.0}),
        ("high drag, low breakup and high disposal", "breakup_model",
         {**nominal, **high_drag, **good, "solar_amplitude": 0.8, "lifetime": 10.0}),
        ("high drag, low breakup and high disposal", "mocat3",
         {**nominal, **high_drag, **good, "solar_amplitude": 0.3, "lifetime": 5.0, "delta": 2.0}),
        ("fitted drag, fragments x2, low constellation disposal", "mocat3",
         {**nominal, **fitted, "fragment_scale": 2.0, "disposal_constellation": 0.85}),
    ]


def main() -> int:
    setup_b, info = build_setup("breakup_model")
    data = model_json(setup_b, info)
    out = DEMO / "src" / "data" / "model.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"wrote {out.relative_to(REPO)} ({out.stat().st_size / 1024:.1f} KiB)")

    setups = {"breakup_model": setup_b, "mocat3": dataclasses.replace(setup_b, rule="mocat3")}
    presets = {p["id"]: p for p in data["launch_presets"]}
    runs = [(name, rule, v, None) for name, rule, v in golden_cases(data["drag_draws"])]
    fitted = dict(zip(DRAG, data["drag_draws"]["posterior_median"]))
    nominal = {i.name: i.nominal for i in priors.PROJECTION_INPUTS} | {"delta": priors.MOCAT3_DELTA.nominal}
    runs += [("Amazon Leo (Kuiper) added, fitted drag", "breakup_model", {**nominal, **fitted}, "kuiper"),
             ("SpaceX orbital data centres added, mid-range inputs", "breakup_model", nominal, "spacex_odc"),
             ("SpaceX orbital data centres added, MOCAT-3 rule", "mocat3", nominal, "spacex_odc")]
    cases = []
    for name, rule, v, pid in runs:
        setup = setups[rule] if pid is None else dataclasses.replace(setups[rule], added=(fleet(presets[pid]),))
        res = reference_run(setup, v)
        cases.append({"name": name, "rule": rule, "inputs": v, "added": pid, **res})
        print(f"{rule:14s} {name:55s} N(100) {res['totals'][2][min(100, len(res['t']) - 1)]:12,.0f}"
              f"  runaway {res['runaway']}")
    golden = {
        "generated_by": "scripts/export_demo_data.py",
        "commit": git_commit(),
        "solver": f"scipy solve_ivp Radau, rtol {GOLDEN_RTOL}, atol {GOLDEN_ATOL}, analytic Jacobian",
        "study_outputs_names": projection.output_names(),
        "cases": cases,
    }
    out = DEMO / "tests" / "fixtures" / "golden.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(golden, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"wrote {out.relative_to(REPO)} ({out.stat().st_size / 1024:.1f} KiB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
