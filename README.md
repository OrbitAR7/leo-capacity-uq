# leo-capacity-uq

A multi-shell source-sink model of the low Earth orbit (LEO) population, driven by the public satellite catalogue, with a variance-based sensitivity analysis of its long-term projections.

## Main results

![Sobol' total indices by altitude band](results/figures/sobol_total_by_band.png)

*Which inputs drive the uncertainty of the 100-year fragment count, by altitude band (Sobol' total index, 95% intervals, two collision outcome rules).*

- Over the input ranges used here, one assumption dominates the uncertainty of 50-200-year fragment projections at every altitude: how often derelict objects explode. Its total Sobol' index for the 100-year fragment count is 0.76 (95% interval 0.72-0.81). Its input range spans about two orders of magnitude, so this ranking reflects how poorly that rate is known as much as the physics.
- Drag-related inputs share the lead below 700 km.
- End-of-life disposal and collision avoidance matter little at today's population. Interactions between inputs are small (first-order indices sum to 0.94-1.00).
- Both results run against two of the starting expectations (below).
- These indices use **literature-based input ranges, not a posterior fitted to data**. Before any fitting, the model also keeps too much catalogued debris: in 2025 its 90% band is 12,800-32,000 objects against 9,983 catalogued.

## Problems

Which assumptions control long-term predictions of the LEO debris population: fragment counts, drag and solar activity, end-of-life disposal, or collision avoidance? How well defined is the runaway threshold, and how uncertain is it once the model is fitted to the catalogue history? Which parameters can that history identify at all?

This version answers the first question over prior ranges. Fitting the model to the 1957-2010 catalogue history, re-ranking the inputs over the fitted posterior, and the threshold analysis are in progress.

## Methods

- **Model.** Three species (active satellites, derelict intact objects, fragments ≥ 10 cm) on 36 shells of 50 km from 200 to 2000 km:
  - drag from an exponential atmosphere scaled for solar activity;
  - collisions at kinetic-gas rates, with fragment counts from the NASA standard breakup model (Johnson et al. 2001; Krisko 2011);
  - explosions of derelicts;
  - end of life with partial disposal.

  Every equation, constant and source is in [docs/models.md](docs/models.md), with dimension checks.
- **Catalogue.** CelesTrak SATCAT and GCAT (McDowell) snapshots. Yearly LEO stocks and flows use GCAT's separation dates, because SATCAT gives debris its parent's launch date. Breakup events are extracted from debris that shares a parent and a separation day.
- **Projection.** 200 years from the catalogued end-2025 population, with launches held at the 2021-2025 mean per shell (2,811 payloads and 80 rocket stages a year).
- **Sensitivity.** Ten uncertain inputs on stated ranges ([priors.py](src/leo_capacity_uq/priors.py)):
  - Morris screening;
  - Sobol' first-order and total indices by Saltelli sampling (N = 2048, 24,576 runs), with bootstrap intervals (Saltelli et al. 2010; Jansen 1999).

  Outputs: log fragment count in five altitude bands at 50, 100 and 200 years, and the time for fragments to double. Methods and their tests are written from the published descriptions.
- **Collision outcome rule** as a structural choice. The study is run separately with the breakup-model rule (this repository's default) and with the disabling and lethal outcome matrix of MOCAT-3 (D'Ambrosio et al. 2022). A paired run then measures how far the rule itself moves the projections.
- **Hindcast.** 1957-2025, before any fitting:
  - launches, large breakups (at least 50 catalogued pieces) and mission-related objects are taken from the catalogue as forcing;
  - observed F10.7 drives the atmosphere;
  - 256 draws over the same input ranges.

## Findings

All indices below are conditional on the input ranges in [priors.py](src/leo_capacity_uq/priors.py), on constant 2021-2025 launch rates, and on the starting population. Several ranges are assumptions, and the explosion-rate range spans two decades, so the ranking says as much about what is not yet known as about the physics.

**1. Explosion rate dominates the uncertainty everywhere. Drag shares the lead only below 700 km.**

Total indices of the 100-year fragment count with the breakup-model rule (95% intervals in [results/sobol_breakup_model.md](results/sobol_breakup_model.md)):

| Input | 200-500 km | 500-700 km | 700-900 km | 900-1200 km | 1200-2000 km |
|---|---|---|---|---|---|
| Explosion rate of derelicts | 0.30 | 0.49 | 0.61 | 0.74 | 0.86 |
| Fragment ballistic coefficient | 0.25 | 0.25 | 0.19 | 0.02 | 0.00 |
| Mean atmospheric density | 0.23 | 0.15 | 0.09 | 0.01 | 0.00 |
| Fragments per breakup | 0.09 | 0.10 | 0.13 | 0.16 | 0.13 |
| Derelict ballistic coefficient | 0.08 | 0.02 | 0.00 | 0.00 | 0.00 |
| Disposal at end of life | 0.04 | 0.01 | 0.00 | 0.08 | 0.01 |
| Collision-avoidance failure (either) | 0.03 | 0.00 | 0.00 | 0.00 | 0.00 |
| Lifetime, solar-cycle amplitude | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |

The expectation that drag dominates below about 700 km holds; the expectation that disposal and avoidance dominate above 800 km does not at today's population.

- Below 700 km, the drag-related inputs together match or exceed the explosion rate.
- Above 800 km, disposal reaches 0.08 at 100 years and avoidance failure stays below 0.01, while the explosion rate reaches 0.6-0.9.
- Disposal grows with horizon: its total index for all fragments is 0.03 at 100 years and 0.15 at 200 years.
- The solar-cycle amplitude has no effect on 50-200-year counts. Its cycles average out, and only the mean density matters.

The figure under Main results shows these indices with their intervals for both collision outcome rules. The two rules give the same ranking, and MOCAT-3's disabling ratio has no measurable effect.

**2. Interactions are small.**

The first-order indices sum to 0.94-1.00 in every band and at every horizon under both rules. Interactions are small over these ranges, contrary to the expectation that they grow at long horizons. Each input's effect can be read on its own.

![Sum of first-order indices](results/figures/first_order_sum.png)

*Sum of first-order indices of log fragment count, by altitude band and horizon. One means no interactions.*

**3. The spread of the projection is wide, and the collision rule moves it little at today's population.**

With the breakup-model rule, total catalogued-size fragments in LEO (9,983 at the end of 2025) are:

| Horizon | Median | 90% range |
|---|---|---|
| 100 years | 17,000 | 6,700-85,000 |
| 200 years | 43,000 | 10,000-275,000 |

The median time for fragments to double is 116 years; 5% of runs double within 20 years.

Paired runs on the same 513 input draws show what the outcome rule itself does ([results/rule_comparison.md](results/rule_comparison.md)):

- The MOCAT-3 rule raises the 100-year total by a median of 4% (5-95%: −1% to +15%) and the 200-year total by 7% (up to +31%).
- It also produces the only runaway runs, more than 10⁸ objects within 200 years: 122 of 26,624 in its Sobol' study, none under the breakup-model rule.
- At MOCAT-3's own capacity populations, about 10⁷ satellites, the same rule changes the equilibrium debris by a factor of about 50 (Finding 5). How much the rule matters depends on how many active satellites there are.

**4. Before fitting, the model keeps too much debris, because catalogued debris decays faster than the input ranges allow.**

![Prior-predictive hindcast](results/figures/hindcast_prior.png)

*Year-end LEO stocks from the catalogue (black) against the model run from 1957 with catalogue launches, large breakups and observed solar activity as forcing. The band covers 90% of 256 draws over the input ranges.*

- **Debris.** The 90% band covers the catalogued count in 83% of years before 1981 and 40% in 1981-2000. From 2001 on it covers none: the band lies wholly above the catalogue.
- **The excess comes from decay.** With collisions and explosions switched off, the model still holds about 15,000 debris objects in 2025 against 9,983 catalogued. Placing debris at its perigee instead of its mean altitude removes about 40% of the excess.
- **What the history can identify.** Drag on fragments enters through the product of their ballistic coefficient and the air density, so the catalogue history can constrain that product but not each factor. This bears directly on the identifiability question.
- **Intact objects** are too high before 2000, likely because the model treats every active satellite as drag-free, although many early payloads flew low and reentered within weeks.
- These misfits are reported, not tuned away. The calibration will show whether fitted values close them.

**5. The model reproduces the published MOCAT-3 capacity results to within about 20%.**

With MOCAT-3's own outcome rule and parameters ([results/mocat3_comparison.md](results/mocat3_comparison.md); D'Ambrosio et al. 2022, arXiv:2206.05345):

- capacity at a 7% allowed shortfall is 1.01×10⁷ satellites against their 1.26×10⁷ (ratio 0.80); debris is 4.6×10⁵ against 5.0×10⁵;
- the equilibrium is stable, and the altitude profiles match.

At allowed shortfalls of 35-50%, shells near 700 km reach a fold, where stable and unstable equilibria meet, before the shortfall limit, and capacity stops at 1.6×10⁷. The paper reports 2.3-2.9×10⁷ and no fold. The differences and their likely causes are tabulated in [docs/models.md](docs/models.md) §9.

**6. A catalogue history built from SATCAT launch dates triples the apparent LEO debris of 2000.**

Fragments carry their parent's launch date, which gives 14,710 LEO debris objects at the end of 2000, against 4,909 when they are dated by separation ([results/catalogue_history.md](results/catalogue_history.md)).

**Prior work and novelty.**

- A December 2026 search found no variance-based sensitivity study of a source-sink LEO model.
- Related work: Sobol' indices on NASA's Debris Assessment Software for single missions (Chandramouli and Shockley, AMOS 2025); scenario and one-at-a-time studies on source-sink and Monte Carlo models (Somma et al. 2018; Dolado-Pérez et al. 2015); MOCAT-SSEM parameter filtering against a Monte Carlo model (Ashley et al. 2024); stochastic and bifurcation analyses without calibration (Gopalan, Behera, Choi and Honnappa, arXiv 2026).
- The new parts here are the variance decomposition over this model's inputs and, still to come, the conditioning on catalogue data.

## Verification

- **Tests.** 135 tests in under 10 s, with 99% coverage of `src/`:
  - closed-form steady states and decay;
  - an accounting identity that every integration conserves to 10⁻¹²;
  - analytic Jacobians against finite differences;
  - breakup-model counts against hand calculations;
  - Saltelli and Morris against the Ishigami function and functions with known effects.
- **Catalogue counts** agree with ESA's 2026 Space Environment Report and NASA's September 2026 box score within 5% (payloads +2.4%, rocket bodies +2.4%, debris +3.8%, 2025 reentries within 5%, box score within 2.8%). The exception is ESA's count of rocket bodies added in 2025 (286 against 110), which is unexplained.
- **Comparison with MOCAT-3** (Finding 5).

## Gaps

- **Indices are over assumed ranges.** The fit to the catalogue history, posterior-conditioned indices, a polynomial-chaos cross-check and the threshold analysis come next.
- **Hindcast misfit** in debris decay and early intact objects (Finding 4).
- **Rate equations cannot resolve individual events.** Collisions and explosions are expected rates; fluctuations near a threshold are not represented. A full list of what a rate-equation model leaves out is in [docs/models.md](docs/models.md) §10.
- **Simplified objects.**
  - Near-circular orbits at mean altitude.
  - One mass, radius and ballistic coefficient per species.
  - Rocket bodies and dead satellites share one species.
  - Active satellites are drag-free.
- **Simplified environment.**
  - Launch rates are held constant.
  - The atmosphere is static exponential, scaled for solar activity.
- **Data limits.**
  - Payload altitudes for deorbited constellation satellites are their insertion orbits.
  - About 50 objects launched before 2026 but catalogued after July 2026 are in a GCAT file that is not used.
  - ESA's count of rocket bodies added in 2025 is not reproduced.
- **Unverified references.** Several bibliography entries are marked unverified in [docs/references.bib](docs/references.bib).

## Reproduce

```bash
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps -e .
python scripts/fetch_data.py
python scripts/run_all.py
```

`run_all.py` regenerates every table in `results/` and the figures in about 30 minutes on 12 cores (28.6 min measured). Almost all of that is the two Sobol' studies. Seeds are fixed. The fast test suite runs with `python -m pytest`.

## Data

Public files, none of which needs an account: two satellite catalogues, daily space-weather indices, and two published reports used only for spot checks. They are listed with source, size, SHA-256 and retrieval time in [data/MANIFEST.md](data/MANIFEST.md), and are not committed.

- Satellite catalogue from CelesTrak (<https://celestrak.org>), used under the CelesTrak usage policy.
- Data from GCAT (J. McDowell, planet4589.org/space/gcat): McDowell, Jonathan C., 2020. General Catalog of Artificial Space Objects, Release 1.8.9, <https://planet4589.org/space/gcat>. Licensed CC-BY-4.0.
- Daily space-weather indices compiled by CelesTrak from GFZ Potsdam, SIDC, NRCan and NOAA SWPC.
- ESA's Annual Space Environment Report (issue 10.1, September 2026) and NASA's Orbital Debris Quarterly News 30(3), read only to check catalogue counts.

The catalogues and the space-weather file are replaced at the same URL as they are updated, so the manifest pins the snapshot used here. A fresh download will not match it. The GCAT snapshot used for every result is archived unchanged, with its citation, in the [gcat-snapshot-2026-12-04](https://github.com/OrbitAR7/leo-capacity-uq/releases/tag/gcat-snapshot-2026-12-04) release. The CelesTrak files are not mirrored; a new download gives a newer copy, and the manifest records which copy was used.

## Licence

MIT for the code. The data files keep their providers' terms, listed in the manifest.
