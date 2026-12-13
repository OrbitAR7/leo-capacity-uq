#!/usr/bin/env python3
"""Fit the hindcast inputs to the catalogue's 1957-2010 flows and check the fit on 2011-2025.

Runs independent DRAM chains (``leo_capacity_uq.mcmc``) on the posterior of
``leo_capacity_uq.calibration``, then

- checks convergence (split R-hat and effective sample size);
- tabulates, for every input, how far the data narrow its range (posterior
  over prior variance of its position in the range);
- runs the hindcast to 2025 for draws from the posterior and from the prior,
  and compares binned flows and year-end stocks with the catalogue, in the
  fitting window and in the held-out years.

Writes results/calibration.md, results/calibration_posterior.csv and
results/hindcast_posterior.csv. Chains and posterior draws go to
results/cache/calibration.npz (git-ignored); ``--from-cache`` rewrites the
tables from it without sampling again.
"""

from __future__ import annotations

import os

# The model's matrices are small (108 x 108), so one BLAS thread per process
# is several times faster than a threaded BLAS; the scripts run in parallel
# over processes instead. Must be set before NumPy is imported.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.special import expit, logit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, git_commit, header  # noqa: E402

from leo_capacity_uq import calibration as cal  # noqa: E402
from leo_capacity_uq import catalogue as c  # noqa: E402
from leo_capacity_uq import data, hindcast, mcmc  # noqa: E402
from leo_capacity_uq.collisions import D, N, S  # noqa: E402
from leo_capacity_uq.model import SimulationError  # noqa: E402
from leo_capacity_uq.shells import ShellGrid  # noqa: E402

SEED = 20261213
FIRST, FIT_LAST, LAST = 1957, 2010, 2025
MIN_EVENT = 50
MIN_LIFE_YR = 1.0
CACHE = REPO / "results" / "cache" / "calibration.npz"
#: Products the data can identify when their factors cannot be told apart.
PRODUCTS = {
    "B_N x density [m^2/kg]": ("ballistic_N", "density_scale"),
    "B_D x density [m^2/kg]": ("ballistic_D", "density_scale"),
    "explosion rate x fragments per breakup [1/yr]": ("explosion_rate", "fragment_scale"),
}
_POST: cal.Posterior | None = None


def build_posterior() -> cal.Posterior:
    s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
    g = c.load_gcat(data.verify("gcat_satcat.tsv"))
    grid = ShellGrid.uniform(200.0, 2000.0, 36)
    src = hindcast.historical_sources(s, g, grid, FIRST, LAST, min_event=MIN_EVENT, min_life_yr=MIN_LIFE_YR)
    obs = hindcast.observed_flows(s, g, grid, FIRST, LAST, min_event=MIN_EVENT, min_life_yr=MIN_LIFE_YR)
    f107 = hindcast.yearly_f107(data.verify("SW-All.csv"))
    post = cal.Posterior(src, obs, grid, f107, FIRST, FIT_LAST)
    post.gcat = g  # for the observed stocks
    return post


def _init(post):
    global _POST
    _POST = post


def _chain(args):
    k, n, seed = args
    rng = np.random.default_rng([seed, k])
    post = _POST
    while True:  # start from a prior draw away from the edges, with a finite target
        z0 = logit(rng.uniform(0.1, 0.9, post.dim))
        if np.isfinite(post(z0)):
            break
    res = mcmc.dram(post, z0, n, 0.04 * np.eye(post.dim), rng)
    return z0, res


def _predict(z):
    """Hindcast to the last year for one point; None if it fails."""
    post = _POST
    v = post.values(z)
    try:
        x, flows = post.simulate(v, until=LAST)
    except SimulationError:
        return None
    return x[:, S].sum(1) + x[:, D].sum(1), x[:, N].sum(1), cal.model_series(flows)


def sample(post, args):
    with Pool(args.workers, initializer=_init, initargs=(post,)) as pool:
        out = pool.map(_chain, [(k, args.iterations, SEED) for k in range(args.chains)], chunksize=1)
    starts = np.array([o[0] for o in out])
    chains = np.array([o[1].samples for o in out])
    logp = np.array([o[1].logp for o in out])
    stats = np.array([[o[1].accepted_first, o[1].accepted_second, o[1].evaluations] for o in out])
    return starts, chains, logp, stats


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--chains", type=int, default=10)
    ap.add_argument("--iterations", type=int, default=5000)
    ap.add_argument("--draws", type=int, default=256, help="posterior and prior draws for the predictive checks")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--from-cache", action="store_true")
    args = ap.parse_args(argv)
    clock = Clock()
    post = build_posterior()
    inputs = post.inputs
    names = [i.name for i in inputs]

    if args.from_cache:
        z = np.load(CACHE)
        starts, chains, logp, stats = z["starts"], z["chains"], z["logp"], z["stats"]
        sampling_time = float(z["sampling_time"])
    else:
        starts, chains, logp, stats = sample(post, args)
        sampling_time = clock.elapsed()
    m, n, d = chains.shape
    kept = chains[:, n // 2:]  # first half is warm-up
    rhat = mcmc.split_rhat(kept)
    ess = mcmc.effective_sample_size(kept)
    flat = kept.reshape(-1, d)
    rng = np.random.default_rng(SEED)
    pick = flat[rng.choice(flat.shape[0], size=args.draws, replace=False)]
    prior_z = logit(rng.uniform(size=(args.draws, d)))

    with Pool(args.workers, initializer=_init, initargs=(post,)) as pool:
        pred_post = pool.map(_predict, list(pick), chunksize=4)
        pred_prior = pool.map(_predict, list(prior_z), chunksize=4)
    np.savez_compressed(CACHE, starts=starts, chains=chains, logp=logp, stats=stats, draws=pick,
                        prior_draws=prior_z, names=names, sampling_time=sampling_time, commit=git_commit())

    years = post.sources.years
    obs_intact, obs_debris = hindcast.observed_stocks(post.gcat, post.grid, years, min_life_yr=MIN_LIFE_YR)

    def stack(pred):
        ok = [p for p in pred if p is not None]
        return (np.array([p[0] for p in ok]), np.array([p[1] for p in ok]),
                {key: np.array([p[2][key] for p in ok]) for key in ok[0][2]}, len(pred) - len(ok))

    post_intact, post_debris, post_flows, post_failed = stack(pred_post)
    prior_intact, prior_debris, prior_flows, prior_failed = stack(pred_prior)

    # ------------------------------------------------------------ parameters
    u_post = expit(flat)
    phys = np.column_stack([inp.from_unit(u_post[:, j]) for j, inp in enumerate(inputs)])
    u_prior = rng.uniform(size=(20000, d))
    phys_prior = np.column_stack([inp.from_unit(u_prior[:, j]) for j, inp in enumerate(inputs)])
    var_ratio = u_post.var(axis=0) / (1.0 / 12.0)
    corr = np.corrcoef(np.where([i.scale == "log" for i in inputs], np.log(phys), phys).T)
    rows = []
    for j, inp in enumerate(inputs):
        q = np.percentile(phys[:, j], [5, 50, 95])
        rows.append([inp.name, inp.low, inp.high, inp.scale, *q, var_ratio[j], rhat[j], ess[j]])
    with open(REPO / "results" / "calibration_posterior.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["input", "low", "high", "scale", "p05", "p50", "p95", "variance_ratio", "rhat", "ess"])
        for r in rows:
            w.writerow([r[0], f"{r[1]:g}", f"{r[2]:g}", r[3], *(f"{x:.4g}" for x in r[4:7]), f"{r[7]:.3f}",
                        f"{r[8]:.3f}", f"{r[9]:.0f}"])
    product_rows = []
    for label, (a, b) in PRODUCTS.items():
        ia, ib = names.index(a), names.index(b)
        pp = phys[:, ia] * phys[:, ib]
        pr = phys_prior[:, ia] * phys_prior[:, ib]
        product_rows.append((label, np.percentile(pr, [5, 50, 95]), np.percentile(pp, [5, 50, 95]),
                             np.log(pp).var() / np.log(pr).var(), corr[ia, ib]))

    # --------------------------------------------------- predictive checks
    def interval(a):
        return np.percentile(a, [5, 50, 95], axis=0)

    q_post_i, q_post_d = interval(post_intact), interval(post_debris)
    q_prior_i, q_prior_d = interval(prior_intact), interval(prior_debris)
    with open(REPO / "results" / "hindcast_posterior.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        head = ["year", "observed_intact"]
        head += [f"{w_}_intact_{p}" for w_ in ("prior", "posterior") for p in ("p05", "p50", "p95")]
        head += ["observed_debris"]
        head += [f"{w_}_debris_{p}" for w_ in ("prior", "posterior") for p in ("p05", "p50", "p95")]
        w.writerow(head)
        for k, y in enumerate(years):
            w.writerow([y, obs_intact[k], *(f"{x:.1f}" for x in q_prior_i[:, k]), *(f"{x:.1f}" for x in q_post_i[:, k]),
                        obs_debris[k], *(f"{x:.1f}" for x in q_prior_d[:, k]), *(f"{x:.1f}" for x in q_post_d[:, k])])

    def stock_coverage(q, obs, lo, hi):
        sel = (years >= lo) & (years <= hi)
        return float(np.mean((q[0, sel] <= obs[sel]) & (obs[sel] <= q[2, sel])))

    def flow_check(series, flows, draws_z, window):
        """Observed bins, and the 90% predictive interval with negative-binomial noise."""
        lo_year, hi_year = window
        disp = np.array([post.values(z)[f"dispersion_{series.observed}"] for z in draws_z[:len(flows)]])
        sums = []
        for f in flows:
            mu, ends = cal.binned(f, years, series, hi_year)
            sums.append(mu)
        mu = np.maximum(np.array(sums), cal.MEAN_FLOOR)
        obs_b, ends = cal.binned(getattr(post.observed, series.observed), years, series, hi_year)
        keep = ends > lo_year if lo_year > FIRST else np.ones(ends.size, bool)
        keep &= ends - series.bin_years + 1 >= series.start
        draws = rng.negative_binomial(disp[:, None], disp[:, None] / (disp[:, None] + mu))
        q = np.percentile(draws, [5, 50, 95], axis=0)
        return ends[keep], obs_b[keep], q[:, keep], np.percentile(mu, 50, axis=0)[keep]

    ok_post = np.array([p is not None for p in pred_post])
    ok_prior = np.array([p is not None for p in pred_prior])
    flow_tables = []
    for ser in cal.FITTED_SERIES:
        for label, window in (("fit", (FIRST, FIT_LAST)), ("held out", (FIT_LAST, LAST))):
            e, o, qp, _ = flow_check(ser, post_flows[ser.observed], pick[ok_post], window)
            _, _, qr, _ = flow_check(ser, prior_flows[ser.observed], prior_z[ok_prior], window)
            flow_tables.append((ser, label, e, o, qp, qr))

    # ------------------------------------------------------------- report
    acc1, acc2, evals = stats.sum(axis=0)
    lines = [
        "# Calibration of the hindcast to the catalogue's flows",
        "",
        header("calibrate_hindcast.py", clock, seed=SEED),
        "The hindcast's inputs are fitted to three catalogued flows in 1957-2010; 2011-2025 is held out. "
        "Likelihood, priors and the reasons for each choice are in `src/leo_capacity_uq/calibration.py` and "
        "`docs/models.md` §16.",
        "",
        "## Setup",
        "",
        f"- Forcing as in the prior-predictive hindcast, except that objects that stayed in orbit less than "
        f"{MIN_LIFE_YR:g} year are left out of the forcing, the flows and the stocks: "
        f"{post.sources.launch_S.sum():,.0f} payloads, {post.sources.launch_D.sum():,.0f} rocket stages and "
        f"{post.sources.injected_N.sum():,.0f} debris objects remain in 1957-2025.",
        "- Fitted series (negative binomial, one dispersion each):",
    ]
    for ser in cal.FITTED_SERIES:
        k, _ = cal.binned(getattr(post.observed, ser.observed), years, ser, FIT_LAST)
        lines.append(f"  - {ser.observed.replace('_', ' ')}: {ser.bin_years}-year bins from {ser.start} to "
                     f"{FIT_LAST}, {k.size} bins, {k.sum():,.0f} objects;")
    lines += [
        "  - payload decays are not fitted; they are compared below.",
        f"- {m} DRAM chains of {n} iterations from prior draws; the first half of each is warm-up. "
        f"Acceptance {acc1 / (m * n):.0%} at the first stage and {acc2 / (m * n):.0%} at the second; "
        f"{evals:,} model runs in {sampling_time / 60:.0f} min.",
        f"- Convergence: largest split R-hat {rhat.max():.3f}, smallest effective sample size {ess.min():.0f} "
        f"(of {m * (n - n // 2):,} kept draws).",
        f"- Predictive checks: {args.draws} posterior draws and {args.draws} prior draws run to {LAST} "
        f"(failed: {post_failed} and {prior_failed}).",
        "",
        "## What the data pin down",
        "",
        "Variance ratio: posterior over prior variance of the input's position in its range (uniform, or uniform "
        "in the logarithm). Near 1, the data say nothing beyond the range; near 0, they fix the input.",
        "",
        "| Input | Range | Posterior median [90%] | Variance ratio | R-hat | ESS |",
        "|---|---|---|---|---|---|",
    ]
    for r, inp in zip(rows, inputs):
        lines.append(f"| {inp.label} | {r[1]:g} to {r[2]:g} {inp.unit} | {r[5]:.3g} [{r[4]:.3g}, {r[6]:.3g}] | "
                     f"{r[7]:.2f} | {r[8]:.3f} | {r[9]:.0f} |")
    lines += ["", "Products whose factors enter the data together:", "",
              "| Product | Prior median [90%] | Posterior median [90%] | Variance ratio (log) | "
              "Posterior correlation of the factors (log) |", "|---|---|---|---|---|"]
    for label, pr, pp, vr, cr in product_rows:
        lines.append(f"| {label} | {pr[1]:.3g} [{pr[0]:.3g}, {pr[2]:.3g}] | {pp[1]:.3g} [{pp[0]:.3g}, {pp[2]:.3g}] | "
                     f"{vr:.2f} | {cr:+.2f} |")
    big = [(names[i], names[j], corr[i, j]) for i in range(d) for j in range(i + 1, d) if abs(corr[i, j]) > 0.5]
    if big:
        lines += ["", "Other posterior correlations above 0.5 in magnitude (log scale for log inputs): " +
                  "; ".join(f"{a} and {b} {r:+.2f}" for a, b, r in big
                            if (a, b) not in [tuple(v) for v in PRODUCTS.values()]) + "."]

    lines += ["", "## Flows: observed against the 90% predictive interval", "",
              "Intervals include the negative-binomial noise. Bins are labelled by their last year.", ""]
    for ser, label, e, o, qp, qr in flow_tables:
        inside_p = np.mean((qp[0] <= o) & (o <= qp[2])) if o.size else np.nan
        inside_r = np.mean((qr[0] <= o) & (o <= qr[2])) if o.size else np.nan
        lines += [f"**{ser.observed.replace('_', ' ').capitalize()}, {label}** (inside: posterior {inside_p:.0%}, "
                  f"prior {inside_r:.0%})", "",
                  "| Bin | Observed | Posterior median [90%] | Prior median [90%] |", "|---|---|---|---|"]
        for j in range(e.size):
            lines.append(f"| {e[j]} | {o[j]:,.0f} | {qp[1, j]:,.0f} [{qp[0, j]:,.0f}, {qp[2, j]:,.0f}] | "
                         f"{qr[1, j]:,.0f} [{qr[0, j]:,.0f}, {qr[2, j]:,.0f}] |")
        lines.append("")

    lines += ["**Payload decays (not fitted)**, 5-year bins", "",
              "| Bin | Observed | Posterior median [90% of the model mean] |", "|---|---|---|"]
    pay = cal.Series("payload_decays", "", 5, FIRST)
    mu = np.array([cal.binned(f, years, pay, LAST)[0] for f in post_flows["payload_decays"]])
    ob, ends = cal.binned(post.observed.payload_decays, years, pay, LAST)
    qm = np.percentile(mu, [5, 50, 95], axis=0)
    for j in range(ends.size):
        if ends[j] - 4 >= 1961:
            lines.append(f"| {ends[j]} | {ob[j]:,.0f} | {qm[1, j]:,.0f} [{qm[0, j]:,.0f}, {qm[2, j]:,.0f}] |")

    lines += ["", "## Year-end stocks: share of years inside the 90% band (model spread only)", "",
              "| Period | Intact, prior | Intact, posterior | Debris, prior | Debris, posterior |",
              "|---|---|---|---|---|"]
    for lo, hi in ((1957, 1980), (1981, 2000), (2001, 2010), (2011, 2025)):
        lines.append(f"| {lo}-{hi} | {stock_coverage(q_prior_i, obs_intact, lo, hi):.0%} | "
                     f"{stock_coverage(q_post_i, obs_intact, lo, hi):.0%} | "
                     f"{stock_coverage(q_prior_d, obs_debris, lo, hi):.0%} | "
                     f"{stock_coverage(q_post_d, obs_debris, lo, hi):.0%} |")
    lines += ["", "| Year | Intact, observed | Intact, posterior [90%] | Debris, observed | Debris, prior [90%] | "
              "Debris, posterior [90%] |", "|---|---|---|---|---|---|"]
    for y in (1970, 1980, 1990, 2000, 2005, 2010, 2015, 2020, 2025):
        k = int(np.flatnonzero(years == y)[0])
        lines.append(f"| {y} | {obs_intact[k]:,} | {q_post_i[1, k]:,.0f} [{q_post_i[0, k]:,.0f}, {q_post_i[2, k]:,.0f}] "
                     f"| {obs_debris[k]:,} | {q_prior_d[1, k]:,.0f} [{q_prior_d[0, k]:,.0f}, {q_prior_d[2, k]:,.0f}] | "
                     f"{q_post_d[1, k]:,.0f} [{q_post_d[0, k]:,.0f}, {q_post_d[2, k]:,.0f}] |")
    (REPO / "results" / "calibration.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
