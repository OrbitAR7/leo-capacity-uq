# Model

This file states every equation, constant and parameter of the source-sink model, with its source and a dimension check. Code references are to `src/leo_capacity_uq/`.

## 1. Units and conventions

| Quantity | Unit |
|---|---|
| Time | year (Julian, 365.25 d) |
| Altitude, shell width | km above a spherical Earth, R_E = 6378.137 km |
| Shell volume | km³ |
| Counts | objects (real numbers; expected values) |
| Rates | objects per year |
| Mass | kg |
| Collision radius | m |
| Ballistic coefficient B = C_D A / m | m² kg⁻¹ |
| Density | kg m⁻³ |
| Relative collision speed | km s⁻¹ |

Drag is evaluated in SI units and converted to km yr⁻¹ once (`model._decay_speed_km_yr`).

## 2. Shells

K contiguous shells with edges h_0 < h_1 < … < h_K (`shells.ShellGrid`). Shell k has centre h̄_k = (h_k + h_{k+1})/2, width Δ_k = h_{k+1} − h_k and volume

  V_k = (4/3) π [(R_E + h_{k+1})³ − (R_E + h_k)³].

The default grid is 36 shells of 50 km from 200 to 2000 km.

## 3. State and species

x_{s,k} is the number of objects of species s in shell k:

- **S**, active satellites. They hold their orbit (no drag) until the end of their operational life.
- **D**, derelict intact objects: failed or retired satellites and rocket bodies left in orbit.
- **N**, tracked fragments with characteristic length L_c ≥ 0.1 m, the nominal catalogue threshold in LEO.

Each species has a single mean mass m_s, collision radius r_s and ballistic coefficient B_s.

## 4. Rate equations

For every shell k (`model.SourceSinkModel.rhs`):

  dS_k/dt = λ_{S,k}(t) + e_{S,k}(t) − S_k/τ + Σ_r ν_{r,S} C_{r,k}

  dD_k/dt = λ_{D,k}(t) + e_{D,k}(t) + (1 − P_M) S_k/τ − d_{D,k} D_k + d_{D,k+1} D_{k+1} − ε D_k + Σ_r ν_{r,D} C_{r,k}

  dN_k/dt = e_{N,k}(t) − d_{N,k} N_k + d_{N,k+1} N_{k+1} + n_x ε D_k + Σ_r ν_{r,N} C_{r,k}

with

| Symbol | Meaning | Unit |
|---|---|---|
| λ_{S,k}, λ_{D,k} | launches into S and D (rocket bodies) | yr⁻¹ |
| e_{s,k} | external sources, such as dated fragmentation events | yr⁻¹ |
| τ | operational lifetime | yr |
| P_M | fraction of satellites disposed of (removed) at end of life | – |
| d_{s,k} | drag rate coefficient, Section 5 | yr⁻¹ |
| ε | explosion probability per derelict per year | yr⁻¹ |
| n_x | fragments per explosion, Section 7 | – |
| C_{r,k} | rate of collision channel r in shell k, Section 6 | yr⁻¹ |
| ν_{r,s} | change of species s per collision of channel r | – |

The term d_{s,k+1} x_{s,k+1} is the drag inflow from the shell above. For the top shell it is zero, unless the MOCAT-3 boundary option is used (Section 9). Objects leaving shell 0 are removed.

**Dimension check.** Every term is objects per year: λ and e are yr⁻¹; S/τ is objects/yr; d and ε are yr⁻¹ multiplying counts; n_x and ν are dimensionless; C is yr⁻¹.

### Accounting identity

Six running totals are integrated alongside the state (`model.TALLY_NAMES`): launched, external, top inflow, disposed, decayed (left shell 0) and fragmentation net (fragments created minus objects destroyed by collisions and explosions). Summing the rate equations over species and shells, the drag transfers between shells cancel, and

  Σ x(t) − Σ x(0) = launched + external + top inflow − disposed − decayed + fragmentation net.

The tests check this at random states to 10⁻¹² relative, and along integrated trajectories with every process switched on.

## 5. Drag

For a circular orbit of semi-major axis a, the drag acceleration is ½ ρ v² B with v² = μ/a. The orbital energy E = −μ/(2a) changes at dE/dt = −½ ρ B v³, and dE/dt = (μ/(2a²)) da/dt, so

  da/dt = −ρ B v³ a² / μ = −ρ B √(μ a).

This is the drag law of D'Ambrosio et al. (2022, Eq. 14), with B = C_D A / m.

**Dimension check.** ρ B has units kg m⁻³ · m² kg⁻¹ = m⁻¹. √(μ a) has units √(m³ s⁻² · m) = m² s⁻¹. The product is m s⁻¹.

The rate at which objects leave shell k is the decay speed at the shell centre divided by the shell width:

  d_{s,k} = B_s ρ(h̄_k) f(t) √(μ (R_E + h̄_k)) / Δ_k, converted to yr⁻¹ (`SourceSinkModel.drag_rates`),

where f(t) is a density multiplier for solar activity (default 1). Units: (km yr⁻¹)/km = yr⁻¹. Active satellites are drag-free. Evaluating the speed at the shell centre is a first-order approximation; decay across a 50 km shell is not uniform.

**Atmosphere.** ρ(h) = ρ₀,ᵢ exp(−(h − h₀,ᵢ)/Hᵢ) in the layer h₀,ᵢ ≤ h < h₀,ᵢ₊₁ (`atmosphere.exponential_density`). The 28 rows from 0 to 1000 km are those of Vallado (2013), Table 8-4, built from the U.S. Standard Atmosphere 1976 and CIRA-72. They were checked row by row against an independent transcription (SatelliteToolboxAtmosphericModels.jl, `src/exponential/constants.jl`) on 4 Dec 2026. Above 1000 km the last layer (h₀ = 1000 km, ρ₀ = 3.019×10⁻¹⁵ kg m⁻³, H = 268 km) is extended. This is a static, mean-activity model. Solar activity enters only through f(t). For the hindcast, f(t) will be driven by observed F10.7.

## 6. Collisions

**Rate coefficient** (`collisions.collision_rate_coefficient`; kinetic-gas model, Kessler and Cour-Palais 1978; D'Ambrosio et al. 2022, Eqs. 6-7):

  φ_{ij,k} = π (r_i + r_j)² v_rel / V_k.

Units: radii converted to km and v_rel to km yr⁻¹, so km² · km yr⁻¹ / km³ = yr⁻¹. A shell holding x_i and x_j objects has φ x_i x_j collisions per year between them (for i ≠ j).

**Channels.** A collision rule is a list of channels r = (i, j, multiplier μ_r, change ν_r). The rate is

  C_{r,k} = μ_r φ_{ij,k} x_{i,k} x_{j,k}.

μ_r carries the avoidance failure fraction for pairs that include an active satellite (α_SS for S–S, α for S with D or N) and, in the default rule, a factor ½ for like pairs, so that each unordered pair is counted once.

### Default rule: NASA breakup model (`collisions.breakup_model_reactions`)

For a pair (i, j), the heavier object is the target t and the other the projectile p. The specific energy is

  E* = ½ m_p v_rel² / m_t   (J kg⁻¹, v in m s⁻¹).

- **Catastrophic** (E* ≥ 40 J g⁻¹ = 4×10⁴ J kg⁻¹; Johnson et al. 2001): both objects are destroyed and n_c = 0.1 (m_t + m_p)^0.75 L_c^−1.71 fragments are created.
- **Non-catastrophic:** the projectile is destroyed and n_nc = 0.1 (m_p v²)^0.75 L_c^−1.71 fragments are created, with v in km s⁻¹. An active target is disabled and becomes D; an inert target is unchanged.

The fragment formulas are Krisko (2011), Eqs. 2-4, which restate Johnson et al. (2001). M is in kg and L_c in m, both divided by their unit, so the counts are dimensionless. The 40 J/g threshold is from Johnson et al. (2001) as cited by secondary sources; the original paper has not been read (marked unverified in `docs/references.bib`).

With the masses used so far (S and D 223 kg, N 0.64 kg, v_rel = 10 km/s), every pair is catastrophic. A tracked fragment hitting a satellite gives E* = 143 J/g and 296.6 fragments.

Hand-checked cases (`tests/test_breakup.py`):

| Case | E* [J/g] | Outcome | Fragments ≥ 10 cm |
|---|---|---|---|
| 1000 kg target, 10 kg projectile, 10 km/s | 500 | catastrophic, M = 1010 kg | 918.84 |
| 1000 kg target, 0.5 kg projectile, 10 km/s | 25 | non-catastrophic, M = 50 kg | 96.43 |
| 223 kg satellite, 0.64 kg fragment, 10 km/s | 143.5 | catastrophic, M = 223.64 kg | 296.59 |
| 1000 kg target, 0.8 kg projectile, 10 km/s | 40.0 | catastrophic (threshold inclusive) | – |
| Explosion, S = 1 | – | – | 238.86 |

## 7. Explosions

Each derelict explodes with probability ε per year. An explosion removes it and creates n_x = 6 S_x L_c^−1.6 fragments (Krisko 2011, Eq. 1), where S_x is the empirical scaling factor, between 0.1 and 1 depending on body type. Rocket bodies and satellites are not yet separate species, so one ε and one S_x apply to all derelicts.

## 8. Constants and parameters

| Name | Value | Unit | Source |
|---|---|---|---|
| μ_E | 3.986004418×10¹⁴ | m³ s⁻² | WGS 84, NIMA TR8350.2 (2000), Table 3.1 |
| R_E | 6378.137 | km | WGS 84 semi-major axis, same table |
| Year | 365.25 × 86400 | s | Julian year |
| L_c | 0.1 | m | catalogue threshold in LEO |
| Catastrophic threshold | 40 | J g⁻¹ | Johnson et al. (2001), unverified in the original |
| Atmosphere table | Section 5 | – | Vallado (2013), Table 8-4 |

The parameter values used in the comparison of Section 9 are those of D'Ambrosio et al. (2022), Tables 2-3:

| Parameter | Value |
|---|---|
| τ | 5 yr |
| P_M | 0.95 |
| α_SS, α | 0.01, 0.2 |
| δ (MOCAT-3 only) | 10 |
| v_rel | 10 km s⁻¹ |
| C_D | 2.2 |
| S and D | 223 kg, diameter 1.49 m, area 1.741 m² (B = 0.01718 m² kg⁻¹) |
| N | 0.64 kg, diameter 0.18 m, area 0.02 m² (B = 0.06875 m² kg⁻¹) |

The calibrated parameters and their priors, each with a source, will be tabulated here when the calibration is set up. Until then these values are for testing and comparison only.

## 9. Comparison with MOCAT-3

`scripts/compare_mocat3.py` writes `results/mocat3_comparison.md`. It compares this model with the capacity results of D'Ambrosio, Lifson and Linares (2022, arXiv:2206.05345v1). The run takes about 25 s.

**What is compared.** Their capacity is the largest equilibrium number of active satellites such that, in every shell, the equilibrium count is within a fraction χ̄ of the collision-free count λτ (their Eqs. 19-21). Launch rates are bounded by an altitude-dependent cap (Eq. 23). They search with particle swarm optimisation. Here, because drag couples shells only downward, the same optimum is found shell by shell from the top. In each shell, λ is raised along the stable equilibrium branch until the shortfall reaches χ̄, the branch ends at a fold, or the cap is reached. The stacked shell equilibria satisfy the coupled 20-shell system to a relative residual of 3×10⁻¹⁷. For this run the model uses their outcome matrix (`collisions.mocat3_reactions`, transcribed from their Eqs. 16-18). That matrix includes the disabling ratio δ, and it applies no factor ½ to like pairs.

**Agreement (χ̄ = 7%, collision radius b/2):**

- Total satellites 1.01×10⁷ against their 1.26×10⁷ (ratio 0.80); debris 4.6×10⁵ against 5.0×10⁵ (0.91); launch rate 2.2×10⁶ against 2.7×10⁶ per year.
- Lowest shell: 3.67×10⁶ satellites against their "about 3.5 million".
- The equilibrium is asymptotically stable. The largest real eigenvalue is −0.0044 yr⁻¹, with complex pairs of negative real part, as in their Figs. 6-7. They report one complex pair; we find two.
- Profiles: capacity falls monotonically with altitude. Derelicts peak at 460-500 km. Debris has one peak near 250 km and a higher one near 740 km. All three match the shapes described for their Figs. 3-4.
- Across χ̄ = 1-20%, our satellite totals are a steady 0.80-0.83 of theirs.

**Differences, and their likely causes:**

1. *The steady 20% shortfall in satellites.* The paper does not state its shell volume formula, the Earth radius in √(μR), or whether its radius r in σ = (r_i + r_j)² is b/2 or b. We use exact spherical-shell volumes, R_E + h̄, and r = b/2. With r = b, the shell at 812.5 km has no equilibrium even at the 10 per year lower bound, while the paper reports 130 launches per year there. So r = b is inconsistent with their results, and b/2 is the reading kept. A greedy top-down solve and a global swarm optimum also need not coincide when the cap binds.
2. *Lowest-shell collisions:* 1.6×10⁴ per year against their 5×10⁴. Their count may include disabling events, which at δ = 10 outnumber lethal S–N collisions ten to one, or count ordered pairs. The paper does not define the quantity plotted in its Fig. 5.
3. *χ̄ = 35% and 50%.* Our capacity stops growing: 1.61×10⁷ and 1.57×10⁷, against their 2.27×10⁷ and 2.91×10⁷. One and two shells near 700 km reach a fold, where the stable and unstable equilibria meet, before the shortfall reaches χ̄. Past the fold no equilibrium exists. At the fold the largest eigenvalue is 0 to rounding. The paper does not report folds. Either its optimiser accepted points beyond them, or a modelling difference moves them. This bears directly on the threshold question and will be revisited in the bifurcation analysis.
4. *Top boundary.* The paper sets D_{h+1} = D_h and N_{h+1} = N_h for the top shell. Read as inflow from a virtual shell above holding the same population (`top_shell_mirror`), the top shell has no equilibrium even at 10 launches per year, against their 70. The comparison therefore uses no inflow from above 900 km.
5. *Outcome rule.* With this repository's breakup-model rule and the same inputs, satellite capacity rises to 2.8×10⁷ and debris to 2.6×10⁷. MOCAT-3 disables satellites through δ = 10 at ten times the lethal rate, which removes satellites from S much faster. The breakup-model rule makes every fragment strike on a satellite catastrophic, producing 296.6 fragments instead of 116. The collision outcome rule therefore changes the debris equilibrium by a factor of about 50. It is a structural assumption that the sensitivity study has to carry.

## 10. What a rate-equation model leaves out

The model tracks expected counts in altitude shells. It cannot represent:

- **Individual events and their randomness.** A single collision or explosion is a discrete event, and the model spreads it into a continuous rate. Fluctuations near the runaway threshold can trigger growth earlier than the deterministic threshold suggests (Behera, Gopalan and Honnappa 2026, arXiv:2608.23491). Narrow shells amplify this (Choi, Dhara and Honnappa 2026, arXiv:2608.27133).
- **Orbits other than near-circular,** and therefore highly eccentric objects that cross many shells. Fragments are deposited in the parent's shell, not spread in altitude.
- **Inclination, right ascension and local time.** Collision rates use one mean relative speed and assume objects are uniformly mixed within a shell.
- **Fragment size, mass and area-to-mass distributions.** Each species has one mean mass, radius and ballistic coefficient.
- **Objects smaller than 10 cm,** which are lethal to satellites but are not catalogued.
- **Manoeuvres other than a fixed avoidance failure fraction,** active debris removal, and changes of orbit by active satellites.
- **Atmospheric variation with latitude and local time,** and short-term space weather.

## References

Keys refer to `docs/references.bib`.

- D'Ambrosio, Lifson and Linares 2022 (`dambrosio2022capacity`)
- Johnson, Krisko, Liou and Anz-Meador 2001 (`johnson2001breakup`, original not read)
- Kessler and Cour-Palais 1978 (`kessler1978`, not yet verified)
- Krisko 2011 (`krisko2011breakup`)
- NIMA TR8350.2 2000 (`nima2000wgs84`, not yet verified)
- Vallado 2013 (`vallado2013`, via the transcription named in Section 5)
- Behera, Gopalan and Honnappa 2026 (`behera2026stochastic`); Choi, Dhara and Honnappa 2026 (`choi2026narrow`)
