# leo-capacity-uq

A multi-shell source-sink model of the low Earth orbit (LEO) population, driven by the public satellite catalogue, with a variance-based sensitivity analysis of its long-term projections.

## Main results

![Sobol' total indices by altitude band](results/figures/sobol_total_by_band.png)

*Which inputs drive the uncertainty of the 100-year fragment count, by altitude band (Sobol' total index of log10(1 + N), 95% intervals, two collision outcome rules).*

- Fragments per breakup carries most of the uncertainty. For all fragments at 100 years its total index is 0.56 (95% interval 0.53-0.59), and the explosion rate is second at 0.23 (0.21-0.24). Both scale the fragments each breakup adds, and the catalogue constrains only their product for explosions.
- The leader changes with altitude. Drag inputs lead below 700 km (air density 0.32 and fragment ballistic coefficient 0.30 in 200-500 km). Fragments per breakup leads above 700 km (0.45 to 0.64). The explosion rate is second above 900 km (0.21 and 0.31); in 700-900 km it is level with the fragment ballistic coefficient (0.17 and 0.19).
- End-of-life disposal is split into large-constellation satellites (77% of the payloads launched in 2021-2025, range 0.85-0.99 from their disposal record) and all others (0.5-0.99 from ESA's measured success rates). Their total indices for all fragments at 100 years are 0.04 and 0.06. The constellation input reaches 0.12 in 900-1200 km and 0.13 for all fragments at 200 years.
- Collision avoidance, satellite lifetime and the solar-cycle amplitude contribute 0.01 or less to log counts at 100 years (avoidance reaches 0.06 on counts below 500 km). The solar-cycle result follows from how the cycle is modelled, not from the atmosphere.
- Inputs barely interact on log counts (first-order indices sum to 0.97-1.00 with the breakup-model rule). On the counts themselves the sum for all fragments is 0.91 (0.85-0.98) at 100 years, and 0.53 (0.41-0.65) below 500 km, where the drag inputs interact. Explosion rate × fragments per breakup is 0.04 (−0.00 to 0.09) of the count variance at these ranges, and 0.16 (0.04-0.29) with the explosion range widened to two decades.
- Both collision outcome rules give the same ranking and nearly the same counts to 200 years. The MOCAT-3 rule runs away (more than 10⁸ objects) in 79 of 28,672 runs, all with fragments per breakup near the top of its range and constellation disposal near the bottom; the breakup-model rule in none.
- These indices use **input ranges from the literature and the catalogue, not a posterior fitted to data**. Before any fitting, the model also keeps too much catalogued debris at most of those ranges: in 2025 its 90% band is 13,300-21,600 objects against 9,983 catalogued.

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
- **Projection.** 200 years from the catalogued end-2025 population, with launches held at the 2021-2025 mean per shell (2,811 payloads and 80 rocket stages a year). Starlink, OneWeb, Kuiper, Qianfan and Guowang satellites are 77% of the payloads launched in 2021-2025. Launches are spread over shells as the payloads still in orbit are, which makes constellations 83% of the payloads the projection launches; each shell's disposal fraction weights the constellation and other-payload inputs by its own share.
- **Sensitivity.** Eleven uncertain inputs on stated ranges ([priors.py](src/leo_capacity_uq/priors.py)). The explosion rate is derived from the catalogued fragments of LEO explosions in 2006-2025. The two disposal ranges come from measured disposal records: McDowell's constellation statistics for large constellations, ESA's success rates for other payloads. The other ranges are assumed spans around published values, and say so.
  - Morris screening;
  - Sobol' first-order and total indices by Saltelli sampling (N = 2048, 26,624 runs), with bootstrap intervals (Saltelli et al. 2010; Jansen 1999);
  - the shared interaction of every pair of inputs, from the same runs.

  Outputs: fragment count in five altitude bands at 50, 100 and 200 years, analysed both as log10(1 + N), which measures relative change, and as N, which measures absolute change. The time for fragments to double is the sixth output. Methods and their tests are written from the published descriptions.
- **Collision outcome rule** as a structural choice. The study is run separately with the breakup-model rule (this repository's default) and with the disabling and lethal outcome matrix of MOCAT-3 (D'Ambrosio et al. 2022). A paired run then measures how far the rule itself moves the projections.
- **Hindcast.** 1957-2025, before any fitting:
  - launches, large breakups (at least 50 catalogued pieces) and mission-related objects are taken from the catalogue as forcing;
  - observed F10.7 drives the atmosphere;
  - 256 draws over the same input ranges.

## Findings

All indices below are conditional on the input ranges in [priors.py](src/leo_capacity_uq/priors.py), on constant 2021-2025 launch rates, and on the starting population. Several ranges are assumptions, so the ranking says as much about what is not yet known as about the physics.

**1. Fragments per breakup leads above 700 km and overall; drag inputs lead below 700 km.**

Total indices of log10(1 + N) at 100 years with the breakup-model rule (95% intervals in [results/sobol_breakup_model.md](results/sobol_breakup_model.md)):

| Input | 200-500 km | 500-700 km | 700-900 km | 900-1200 km | 1200-2000 km | all |
|---|---|---|---|---|---|---|
| Fragments per breakup | 0.15 | 0.24 | 0.45 | 0.56 | 0.64 | 0.56 |
| Explosion rate of derelicts | 0.05 | 0.10 | 0.17 | 0.21 | 0.31 | 0.23 |
| Fragment ballistic coefficient | 0.30 | 0.31 | 0.19 | 0.03 | 0.00 | 0.07 |
| Mean atmospheric density | 0.32 | 0.24 | 0.10 | 0.01 | 0.00 | 0.04 |
| Derelict ballistic coefficient | 0.12 | 0.05 | 0.01 | 0.00 | 0.00 | 0.01 |
| Disposal, other satellites | 0.06 | 0.06 | 0.09 | 0.07 | 0.00 | 0.06 |
| Disposal, constellation satellites | 0.01 | 0.00 | 0.00 | 0.12 | 0.04 | 0.04 |
| Collision-avoidance failure (either) | 0.01 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| Lifetime, solar-cycle amplitude | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |

- Below 700 km, the three drag inputs together exceed every other input.
- Above 700 km, fragments per breakup leads. The explosion rate is second above 900 km; in 700-900 km it is level with the fragment ballistic coefficient. The breakup inputs keep their weight across horizons: for all fragments, fragments per breakup is 0.54, 0.56 and 0.57 at 50, 100 and 200 years.
- Disposal grows with the horizon. For all fragments, the constellation input goes from 0.01 at 50 years to 0.04 at 100 and 0.13 at 200, and the other-payload input from 0.03 to 0.06 and 0.08. In 900-1200 km, where most payloads belong to constellations, the constellation input is 0.12 at 100 years.
- Collision avoidance stays at 0.01 or less on log counts, and reaches 0.06 (0.02-0.12) on counts in 200-500 km at 100 years.
- The solar-cycle amplitude has no effect because of how it is modelled. Density is scaled by 1 + A cos(...), whose mean over a cycle is 1 for every amplitude A, and drag is linear in density. So the amplitude cannot change the long-run decay. This is a property of the model's form, not a finding about the atmosphere; [docs/models.md](docs/models.md) §12 says what would test it.
- Morris screening gives the same leaders for all fragments at 100 years: fragments per breakup, explosion rate, then the fragment ballistic coefficient, the two disposal inputs and density, all close together.

**Why disposal is split.** ESA finds that only 5-50% of payloads needing a disposal manoeuvre made one successfully over the last decade, which supports a range of 0.5-0.99. Applied to every payload, that range would treat constellation satellites like all others. But 77% of the payloads launched in 2021-2025 belong to large constellations whose satellites de-orbit as routine, and their own record ([docs/models.md](docs/models.md) §13) supports 0.85-0.99. With the two kinds separated, the two disposal inputs have total indices of 0.04 and 0.06 for all fragments at 100 years.

**How the explosion range changes the ranking.** The explosion rate is drawn from 2-6×10⁻⁴ per derelict per year. This comes from the 205 fragments a year catalogued from LEO explosions in 2006-2025, divided by the derelict count and the fragments per explosion ([docs/models.md](docs/models.md) §13). An earlier version used 10⁻⁵ to 10⁻³, scaled from ESA's count of fragmentations in all orbits, most of which are small. Rerun with that wide range as a sensitivity case (N = 512, [results/sobol_breakup_model_wide_explosion.md](results/sobol_breakup_model_wide_explosion.md)), explosion rate leads at 0.74. A lead for the explosion rate would come from the width of its range, not from the catalogue.

**2. Interactions depend on the output scale. They are negligible for log counts and modest for counts.**

![Sum of first-order indices](results/figures/first_order_sum.png)

*Sum of first-order indices by altitude band and horizon, for log10(1 + N) (top) and for N (bottom), under both collision rules. One means no interactions.*

- On log10(1 + N), the first-order indices sum to 0.97-1.00 in every band and at every horizon under the breakup-model rule. A log turns a product of inputs into a sum, so near-additivity on this scale says the model is close to multiplicative in its inputs, not that the inputs act separately.
- On the count N, the sums for the breakup-model rule are 0.91 (0.85-0.98) for all fragments at 100 years and 0.85 (0.78-0.92) at 200 years. They are lowest at low altitude: 0.53 (0.41-0.65) in 200-500 km and 0.72 (0.62-0.82) in 500-700 km at 100 years.
- The shared interaction of two inputs (the variance in terms that involve both) identifies the pair. Below 500 km it is between the drag inputs: fragment ballistic coefficient × density 0.13 (0.02-0.25) at 100 years. For all fragments it is explosion rate × fragments per breakup, 0.04 (−0.00 to 0.09) at 50 and 100 years; at 200 years, fragments per breakup × constellation disposal, 0.06 (0.01-0.10). Both inputs of the first pair multiply the fragments an explosion adds, so they interact on counts by construction. How much depends on the explosion range: in the wide-range case the same pair is 0.16 (0.04-0.29) at 100 years.
- With the MOCAT-3 rule at 200 years, count-scale indices for all fragments and for 900-1200 km are dominated by its 79 runaway runs (first-order sum 0.23, interval 0.04-0.77) and are not usable; the log-scale indices are.
- Both scales are reported in [results/sobol_breakup_model.md](results/sobol_breakup_model.md). The log scale answers which inputs move the projection by a factor; the count scale answers which inputs move the number of objects.

**3. The spread of the projection is wide; the collision rule changes it little at these ranges.**

With the breakup-model rule, total catalogued-size fragments in LEO (9,983 at the end of 2025) are:

| Horizon | Median | 90% range |
|---|---|---|
| 100 years | 41,000 | 19,000-100,000 |
| 200 years | 118,000 | 42,000-388,000 |

The median time for fragments to double is 47 years (5-95%: 18-104 years). These numbers depend on the launch scenario (2,811 payloads a year, held constant) and on the disposal ranges: at the lower ends (0.85 for constellations, 0.5 for others), about a fifth of the satellites reaching end of life each year stay in orbit as derelicts.

Paired runs on the same 513 input draws show what the outcome rule itself does ([results/rule_comparison.md](results/rule_comparison.md)):

- The MOCAT-3 rule changes the total by a median of +1% at 100 years (5-95%: −2% to +4%) and 0% at 200 years (−4% to +7%). By band, the 95th percentile of the ratio is at most 1.24 (200-500 km at 50 years). The total indices of the two Sobol' studies differ by at most 0.02 on log counts to 100 years and 0.04 at 200 years.
- The MOCAT-3 rule stops 2 of the 513 paired runs as runaway, and 79 of the 28,672 runs of its Sobol' study. All 79 have fragments per breakup above 1.67 times the breakup model's count and constellation disposal below 0.89; most also have a high explosion rate. The breakup-model rule stops none. The MOCAT-3 outcome matrix has no collision that removes a fragment, while the breakup-model rule destroys fragments that collide.
- At MOCAT-3's own capacity populations, about 10⁷ satellites, the same rule changes the equilibrium debris by a factor of about 50 (Finding 5).

**4. Before fitting, the model keeps too much debris at most of the input ranges; the catalogue points to their high-drag corner.**

![Prior-predictive hindcast](results/figures/hindcast_prior.png)

*Year-end LEO stocks from the catalogue (black) against the model run from 1957 with catalogue launches, large breakups and observed solar activity as forcing. The band covers 90% of 256 draws over the input ranges.*

- **Debris.** The 90% band covers the catalogued count in 83% of years before 1981 and 35% in 1981-2000. From 2001 on it covers none: in 2025 it is 13,300-21,600 against 9,983 catalogued ([results/hindcast_prior.md](results/hindcast_prior.md)).
- **What the misfit shows.** At mid-range inputs, with collisions and explosions switched off, the model holds 15,000 debris objects in 2025. So the excess does not come from collisions or explosions. Drag on fragments enters through the product of their ballistic coefficient and the air density. At the top of both ranges (product 0.4 m²/kg, against 0.063 at mid-range), the same run holds 8,900; with collisions and an explosion rate of 10⁻⁴ it holds 10,600, close to the catalogue. The history therefore favours a product of about 0.3-0.4 m²/kg and a low small-breakup explosion rate. Only about 7% of draws have a product above 0.2, which is why the band misses.
- **What it does not show.** It does not show that the ranges exclude the catalogue: one corner fits. It cannot separate the ballistic coefficient from the density, only their product. It cannot separate faster decay from debris placed too high: placing debris at its perigee instead of its mean altitude removes about 40% of the excess at mid-range inputs. And 485 of the 9,983 catalogued objects (5%) are no longer tracked, which the catalogue check excludes (Verification).
- **Intact objects** are too high before 2001 (the band covers no year before 2001). This is likely because the model treats every active satellite as drag-free, although many early payloads flew low and reentered within weeks.
- These misfits are reported, not tuned away. The calibration will show whether fitted values close them, and where in the ranges they sit.

**5. The model reproduces the published MOCAT-3 capacity results to within about 20% in satellites up to an allowed shortfall of 20%, and within a factor of 1.7 in debris.**

With MOCAT-3's own outcome rule and parameters ([results/mocat3_comparison.md](results/mocat3_comparison.md); D'Ambrosio et al. 2022, arXiv:2206.05345):

- satellite capacity is 0.80-0.83 of theirs at allowed shortfalls of 1-20% (1.01×10⁷ against 1.26×10⁷ at 7%);
- debris is 1.30, 0.91 and 1.70 times theirs at 1, 7 and 20%;
- lowest-shell collisions are 1.6×10⁴ a year against their about 5×10⁴, a factor of 3 whose cause is not established;
- the equilibrium is stable, and the altitude profiles match.

At allowed shortfalls of 35-50%, shells near 700 km reach a fold, where stable and unstable equilibria meet, before the shortfall limit, and capacity stops at 1.6×10⁷ (ratios 0.71 and 0.54). The paper reports 2.3-2.9×10⁷ and no fold. The differences and their likely causes are listed in [docs/models.md](docs/models.md) §9.

**6. A catalogue history built from SATCAT launch dates triples the apparent LEO debris of 2000.**

Fragments carry their parent's launch date, which gives 14,710 LEO debris objects at the end of 2000, against 4,909 when they are dated by separation ([results/catalogue_history.md](results/catalogue_history.md)).

**Prior work and novelty.**

- A December 2026 search found no variance-based sensitivity study of a source-sink LEO model.
- Related work: Sobol' indices on NASA's Debris Assessment Software for single missions (Chandramouli and Shockley, AMOS 2025); scenario and one-at-a-time studies on source-sink and Monte Carlo models (Somma et al. 2018; Dolado-Pérez et al. 2015); MOCAT-SSEM parameter filtering against a Monte Carlo model (Ashley et al. 2024); stochastic and bifurcation analyses without calibration (Gopalan, Behera, Choi and Honnappa, arXiv 2026).
- The new parts here are the variance decomposition over this model's inputs and, still to come, the conditioning on catalogue data.

## Verification

- **Tests.** 140 tests in under 10 s, with 99% coverage of `src/`:
  - closed-form steady states and decay;
  - an accounting identity that every integration conserves to 10⁻¹²;
  - analytic Jacobians against finite differences;
  - breakup-model counts against hand calculations;
  - Saltelli, Morris and the pairwise interaction estimator against the Ishigami function and functions with known effects.
- **Catalogue counts** agree with ESA's 2026 Space Environment Report for one year, the end of 2025, within 5%:
  - payloads +2.4%, rocket bodies +2.4%;
  - debris +3.8%, after excluding 485 objects GCAT marks as not tracked recently. With them the excess is +9.1%, and the hindcast's observed series keeps them;
  - 2025 reentries within 5%, and NASA's September 2026 box score within 2.8%.

  ESA's count of rocket bodies added in 2025 (286 against 110) is not reproduced and not explained. No independent yearly tally for earlier years is used.
- **Comparison with MOCAT-3** (Finding 5).

## Gaps

- **Indices are over prior ranges.** Three ranges come from data (explosion rate and the two disposal fractions); the rest are assumed. The fit to the catalogue history, posterior-conditioned indices, a polynomial-chaos cross-check and the threshold analysis come next.
- **No regression tests pin the reported numbers** (indices, hindcast coverage, MOCAT-3 ratios) yet.
- **Disposal by kind of payload.** The constellation share of each shell is fixed at its 2021-2025 value. The other-payload range covers satellites with and without propulsion alike.
- **Solar-cycle amplitude** is modelled on density with a fixed mean, so its effect is zero by construction (Finding 1).
- **Hindcast misfit** in debris and early intact objects (Finding 4).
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

`run_all.py` regenerates every table in `results/` and the figures in about an hour on 12 cores (62.3 min measured, with another job sharing the machine). Almost all of that is the Sobol' studies. Seeds are fixed. The fast test suite runs with `python -m pytest`.

## Data

Public files, none of which needs an account: two satellite catalogues, daily space-weather indices, and two published reports used only for spot checks. They are listed with source, size, SHA-256 and retrieval time in [data/MANIFEST.md](data/MANIFEST.md), and are not committed.

- Satellite catalogue from CelesTrak (<https://celestrak.org>), used under the CelesTrak usage policy.
- Data from GCAT (J. McDowell, planet4589.org/space/gcat): McDowell, Jonathan C., 2020. General Catalog of Artificial Space Objects, Release 1.8.9, <https://planet4589.org/space/gcat>. Licensed CC-BY-4.0.
- Daily space-weather indices compiled by CelesTrak from GFZ Potsdam, SIDC, NRCan and NOAA SWPC.
- ESA's Annual Space Environment Report (issue 10.1, September 2026), read to check catalogue counts and for the disposal and explosion ranges, and NASA's Orbital Debris Quarterly News 30(3), read to check catalogue counts.
- J. McDowell's constellation statistics pages (planet4589.org/space/con, data of 6 December 2026), read for the constellation disposal range.

The catalogues and the space-weather file are replaced at the same URL as they are updated, so the manifest pins the snapshot used here. A fresh download will not match it. The GCAT snapshot used for every result is archived unchanged, with its citation, in the [gcat-snapshot-2026-12-04](https://github.com/OrbitAR7/leo-capacity-uq/releases/tag/gcat-snapshot-2026-12-04) release. The CelesTrak files are not mirrored; a new download gives a newer copy, and the manifest records which copy was used.

## Licence

MIT for the code. The data files keep their providers' terms, listed in the manifest.
