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
| P_M | fraction of satellites disposed of (removed) at end of life; one value, or one per shell (P_M,k) | – |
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

Each derelict explodes with probability ε per year. An explosion removes it and creates n_x = 6 S_x L_c^−1.6 fragments (Krisko 2011, Eq. 1), where S_x is the empirical scaling factor, between 0.1 and 1 depending on body type. Rocket bodies and satellites are not yet separate species, so one ε and one S_x = 1 (the rocket-body value, 238.9 fragments ≥ 10 cm) apply to all derelicts, including dead payloads. Fragment counts are also multiplied by the uncertain fragment scale, so the catalogue constrains only the product of ε and the fragments per explosion.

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

The same species masses, radii and C_D are used in the projections and the hindcast (Sections 12-15), where the ballistic coefficients of D and N are uncertain inputs instead.

## 9. Comparison with MOCAT-3

`scripts/compare_mocat3.py` writes `results/mocat3_comparison.md`. It compares this model with the capacity results of D'Ambrosio, Lifson and Linares (2022, arXiv:2206.05345v1). The run takes about 25 s.

**What is compared.** Their capacity is the largest equilibrium number of active satellites such that, in every shell, the equilibrium count is within a fraction χ̄ of the collision-free count λτ (their Eqs. 19-21). Launch rates are bounded by an altitude-dependent cap (Eq. 23). They search with particle swarm optimisation. Here, because drag couples shells only downward, the same optimum is found shell by shell from the top. In each shell, λ is raised along the stable equilibrium branch until the shortfall reaches χ̄, the branch ends at a fold, or the cap is reached. The stacked shell equilibria satisfy the coupled 20-shell system to a relative residual of 3×10⁻¹⁷. For this run the model uses their outcome matrix (`collisions.mocat3_reactions`, transcribed from their Eqs. 16-18). That matrix includes the disabling ratio δ, and it applies no factor ½ to like pairs.

**Agreement (χ̄ = 7%, collision radius b/2):**

- Total satellites 1.01×10⁷ against their 1.26×10⁷ (ratio 0.80); debris 4.6×10⁵ against 5.0×10⁵ (0.91); launch rate 2.2×10⁶ against 2.7×10⁶ per year.
- Lowest shell: 3.67×10⁶ satellites against their "about 3.5 million".
- The equilibrium is asymptotically stable. The largest real eigenvalue is −0.0044 yr⁻¹, with complex pairs of negative real part, as in their Figs. 6-7. They report one complex pair; we find two.
- Profiles: capacity falls monotonically with altitude. Derelicts peak at 460-500 km. Debris has one peak near 250 km and a higher one near 740 km. All three match the shapes described for their Figs. 3-4.
- Across χ̄ = 1-20%, our satellite totals are a steady 0.80-0.83 of theirs. Debris is less close: 1.30, 0.91, 1.70 times theirs at χ̄ = 1, 7 and 20%. At 35% and 50% the satellite ratio falls to 0.71 and 0.54 (item 3 below). The agreement is therefore within about 20% in satellites up to χ̄ = 20%, and within a factor of 1.7 in debris.

**Differences, and their likely causes:**

1. *The steady 20% shortfall in satellites.* The paper does not state its shell volume formula, the Earth radius in √(μR), or whether its radius r in σ = (r_i + r_j)² is b/2 or b. We use exact spherical-shell volumes, R_E + h̄, and r = b/2. The paper's own areas support b/2: π (1.49/2)² = 1.744 m² against its A = 1.741 m². (With r = b, the shell at 812.5 km also has no equilibrium even at the 10 per year lower bound, while the paper reports 130 launches per year there.) A greedy top-down solve and a global swarm optimum also need not coincide when the cap binds.
2. *Lowest-shell collisions:* 1.6×10⁴ per year against their 5×10⁴. Their count may include disabling events, which at δ = 10 outnumber lethal S–N collisions ten to one, or count ordered pairs. The paper does not define the quantity plotted in its Fig. 5.
3. *χ̄ = 35% and 50%.* Our capacity stops growing: 1.61×10⁷ and 1.57×10⁷, against their 2.27×10⁷ and 2.91×10⁷. One and two shells near 700 km reach a fold, where the stable and unstable equilibria meet, before the shortfall reaches χ̄. Past the fold no equilibrium exists. At the fold the largest eigenvalue is 0 to rounding. The paper does not report folds. Either its optimiser accepted points beyond them, or a modelling difference moves them. This bears directly on the threshold question and will be revisited in the bifurcation analysis.
4. *Top boundary.* The paper sets D_{h+1} = D_h and N_{h+1} = N_h for the top shell. Read as inflow from a virtual shell above holding the same population (`top_shell_mirror`), the top shell has no equilibrium even at 10 launches per year, against their 70. The comparison therefore uses no inflow from above 900 km.
5. *The paper's own equations differ on one term.* Its Γ matrix (Eq. 8) puts α on the D-N collision term, while Eq. 18 and Table 1 do not. The code follows Eq. 18.
6. *Outcome rule.* With this repository's breakup-model rule and the same inputs, satellite capacity rises to 2.8×10⁷ and debris to 2.6×10⁷. MOCAT-3 disables satellites through δ = 10 at ten times the lethal rate, which removes satellites from S much faster. The breakup-model rule makes every fragment strike on a satellite catastrophic, producing 296.6 fragments instead of 116. The collision outcome rule therefore changes the debris equilibrium by a factor of about 50. It is a structural assumption that the sensitivity study has to carry.

## 10. What a rate-equation model leaves out

The model tracks expected counts in altitude shells. It cannot represent:

- **Individual events and their randomness.** A single collision or explosion is a discrete event, and the model spreads it into a continuous rate. Fluctuations near the runaway threshold can trigger growth earlier than the deterministic threshold suggests (Behera, Gopalan and Honnappa 2026, arXiv:2608.23491). Narrow shells amplify this (Choi, Dhara and Honnappa 2026, arXiv:2608.27133).
- **Orbits other than near-circular,** and therefore highly eccentric objects that cross many shells. Fragments are deposited in the parent's shell, not spread in altitude.
- **Inclination, right ascension and local time.** Collision rates use one mean relative speed and assume objects are uniformly mixed within a shell.
- **Fragment size, mass and area-to-mass distributions.** Each species has one mean mass, radius and ballistic coefficient.
- **Objects smaller than 10 cm,** which are lethal to satellites but are not catalogued.
- **Manoeuvres other than a fixed avoidance failure fraction,** active debris removal, and changes of orbit by active satellites.
- **Atmospheric variation with latitude and local time,** and short-term space weather.

## 11. Catalogue data

`catalogue.py` reads two compilations of the public catalogue into one layout (`data/MANIFEST.md` lists the snapshots used):

- **CelesTrak SATCAT.** Launch and decay dates, type (payload, rocket body, debris, unknown), operational status, and the apogee and perigee of the latest element set (for a decayed object, the last one).
- **GCAT** (McDowell; data from GCAT, planet4589.org/space/gcat). Launch date, *separation date*, reentry date, a finer type code, and an orbit from early operations.

**LEO** means perigee ≥ 0 and apogee ≤ 2000 km, the ESA report's definition. Debris counts include mission-related objects (GCAT "components": fairings, adapters, motors).

**Dating.** SATCAT gives every object its parent's launch date, so a debris history built from it places later breakups, and payloads released later from the ISS or from deployers, in years before they existed. In 2000, debris dated by launch is three times the debris dated by separation (14,710 against 4,909 in LEO; `results/catalogue_history.md`). The yearly series therefore use GCAT's separation dates.

**Catalogue date.** Neither source gives the date an object entered the catalogue. Numbers are assigned in order, and payloads and stages are catalogued within days of launch. So the date number *n* was assigned is estimated as the latest launch date of any payload or stage numbered *n* or lower (`catalogue_epoch`). For the largest breakups, the median delay from breakup to cataloguing is 1-5 months, with a long tail.

**Breakup events.** Debris with the same parent and separation day form one event (`breakup_events`). The largest LEO events found this way are the 2007 Fengyun-1C test (3,533 catalogued pieces), the 2021 Kosmos 1408 test (1,805), and the 2009 Cosmos 2251-Iridium 33 collision (1,714 + 656). 71 LEO events with at least 50 pieces hold 21,137 of the 24,454 LEO debris objects GCAT lists.

**Checks** (`scripts/catalogue_history.py`, `tests/test_catalogue.py`):

- All 69,998 SATCAT numbers below 70,000 are in GCAT. Launch dates agree within a day for 99.0% of them, reentry dates for 93.9%.
- Counts agree with ESA's end-2025 LEO tally within 2.4% (payloads, rocket bodies) and 3.8% (debris, after excluding 485 objects GCAT marks as not tracked recently, status OX; with them the excess is 9.1%). Only this one year is compared with an independent tally; the reports in `data/reports` give no yearly table for earlier years. The hindcast's observed debris series keeps the OX objects, so in 2025 it is about 5% above the series that passed the check.
- 2025 reentries agree within 5%, and the NASA box score of 4 August 2026 within 2.8%.
- ESA's count of rocket bodies added in LEO in 2025 (286) is 2.6 times SATCAT's (110), which is not explained.

## 12. Projection setup

`scenario.py` and `projection.py`.

- **Start:** the catalogued LEO population at the end of 2025, by mean altitude. S is the payloads SATCAT lists as operational. D is the other payloads and the rocket bodies. N is debris.
- **Launches:** the 2021-2025 mean per year, held constant.
  - Payloads are spread over shells in proportion to the current orbits of those still in orbit. GCAT's early-operations orbit is the insertion orbit for constellation satellites, about 280 km, far below their operating shells.
  - Rocket stages use GCAT's orbit.
  - **Constellation share.** Payloads whose names start with STARLINK, ONEWEB, KUIPER, QIANFAN or HULIANWANG (Guowang) are counted as large-constellation satellites (`scenario.CONSTELLATION_NAMES`). These are the broadband constellations whose satellites carry propulsion and are planned to leave orbit by manoeuvre. They are 77% of the 2,811 LEO payloads a year launched in 2021-2025 and 83% of those still in orbit, which set the spread over shells. The share c_k in each shell is taken from the same payloads still in orbit (`scenario.constellation_share`). It is 0.75 or more in five of the six shells from 200 to 500 km and in those from 1,050 to 1,250 km, and below 0.25 in seven of the ten shells from 500 to 1,000 km. Other systems ESA counts as constellations, such as Planet's Flock and Swarm's SpaceBEE, have no propulsion for disposal and are counted with the other payloads.
  - **Disposal by shell.** P_M,k = c_k P_M,con + (1 − c_k) P_M,other. The two kinds of satellite share a lifetime and collision properties, so while the mix in each shell follows the launch stream this is the same as tracking them as separate species. The present population's mix differs from the launch stream's, but it is replaced within one lifetime (5-10 years).
- **Solar activity:** f(t) = s (1 + A cos(2π(t + 1)/11)), with t in years from 2026.0, so solar maximum falls at the start of 2025. The mean of f over a cycle is s for every amplitude A, and drag is linear in f, so A cannot change the long-run mean decay. That A has almost no effect on 50-200-year counts follows from this form; it is not a finding about the atmosphere. Real cycle-averaged density depends on the amplitude because density is convex in F10.7; putting the amplitude on F10.7 and mapping it through a density model would capture that.
- **Outputs**, at 50, 100 and 200 years:
  - log₁₀(1 + N) in five altitude bands (200-500, 500-700, 700-900, 900-1200, 1200-2000 km) and in total;
  - the time for the total fragment count to double, censored at 200 years.
- A run is stopped as runaway if the total passes 10⁸ objects.

## 13. Input ranges before calibration

`priors.py` lists every uncertain input with its range, scale (uniform on the value or on its logarithm) and basis. The ranges are tabulated in `results/sobol_breakup_model.md`. Three have a basis in data:

- **Explosion rate, 2×10⁻⁴ to 6×10⁻⁴ per derelict per year (log-uniform).** GCAT lists 205 catalogued fragments a year in 2006-2025 (186 in the first decade, 224 in the second) from LEO breakups other than weapons tests and collisions, grouped by parent and separation day. A modelled explosion gives n_x = 238.9 fragments. The grid holds D = 2,736 derelicts at the end of 2025, and 2,373 on average over 2006-2025 in the hindcast at mid-range inputs. So ε = F / (n_x D) = 3.1×10⁻⁴ to 3.6×10⁻⁴. The range is widened by a factor of about 1.7 either way: upward for fragments never catalogued, downward for more passivation. An earlier version of this study used 10⁻⁵ to 10⁻³, scaled from ESA's 9.8 non-deliberate fragmentations a year in all orbits (ESA 2026, p. 5). Most of those events are small (the median LEO breakup group of 2006-2025 in GCAT has two or three catalogued pieces, depending on the grouping), while each modelled explosion is a full breakup-model event, so that range reached about 650 fragments a year, three times the record. It is kept only as a sensitivity case (`priors.EXPLOSION_RATE_WIDE`, `results/sobol_breakup_model_wide_explosion.md`).
- **Disposal fractions, P_M,con 0.85 to 0.99 and P_M,other 0.5 to 0.99 (uniform).** P_M is the fraction of satellites removed by a manoeuvre at end of life; the rest stay as derelicts and decay by drag. It is split in two because the launch stream is dominated by constellations that de-orbit as routine, while ESA's measured rates describe all payloads.
  - *Large constellations.* McDowell's constellation statistics (`mcdowell2026constellations`, data of 6 December 2026) give the end states of every Starlink, OneWeb and Qianfan satellite. Of the Starlink satellites that reached their operating shell and later ended operations, 1,941 were lowered for disposal or are being lowered, and 169 failed and decayed without control: 0.92 removed by manoeuvre. Counting also the 182 that failed before reaching their shell gives 0.85. OneWeb has 8 removed of 11 (6 lowered, 2 being lowered; 3 failed), a small sample. Qianfan has 22 failed in orbit and none disposed of yet, but it is under 1% of the 2021-2025 launch stream. ESA (2026, Fig. 6.6) finds about 1% of constellation payloads that reached end of life since 2020 left in non-compliant orbits, but that counts natural decay as compliance, so it bounds the failure rate only from below. The range is 0.85 to 0.99. The lower end is the Starlink record with early losses counted as failures; the upper end allows the record to improve towards the near-100% ESA says will be needed. ESA's common target of 90% is not used as the floor, because the record falls short of it once early losses are counted. Operators' own figures were not used: SpaceX's semiannual reports to the FCC were not read in the original.
  - *Other payloads.* ESA (2026, p. 6) reports that over the last decade 5-50% of payloads ending their mission in LEO orbits that do not decay within 25 years disposed of themselves successfully, and that only 54% of payloads above 1000 kg are set to leave orbit within 25 years. 90% is the common target, and the report says near 100% will be needed. The range runs from 0.5 to 0.99. ESA's 88-99% for payloads below 1000 kg is natural compliance, meaning orbits low enough to decay within 25 years; in this model that is drag acting on derelicts, so using it as P_M would count the same decay twice. This range still covers every non-constellation payload, including those with no propulsion, for which the measured rate is near the bottom of ESA's span or zero.

The others are assumed spans around the MOCAT-3 values or around the exponential table, and say so. They set the scale of the indices in Section 14, and the calibration will revisit them.

## 14. Sensitivity analysis

`sensitivity.py`.

- **Design.** Saltelli et al. (2010): matrices A and B of N rows from a scrambled Sobol' sequence in 2d dimensions, and A_B^(i) equal to A with column i (or a group of columns) taken from B.
- **First-order index:** S_i = mean(f_B (f_{A_B^(i)} − f_A)) / V, estimator (b) of Saltelli et al. (2010), Table 2.
- **Total index:** S_Ti = mean((f_A − f_{A_B^(i)})²) / (2V), Jansen's estimator (f).
- **Variance and intervals.** V is the variance of the pooled f_A and f_B. Intervals are percentile bootstrap over rows. Resampling rows ignores the stratification of the scrambled Sobol' sequence, so the intervals are conservative rather than wrong; on Ishigami they cover the analytic values at every N and seed tried.
- **Shared interaction of two inputs:** S_Ti + S_Tj − S_T{ij}, the share of variance in terms that involve both i and j. S_T{ij} = mean((f_{A_B^(i)} − f_{A_B^(j)})²) / (2V), because the two rows share every column except i and j. It needs no extra model runs. On Ishigami it recovers S₁₃ = 0.244 and zero for the other pairs.
- **Output scale.** Fragment outputs are analysed both as log₁₀(1 + N) and as N. The log scale measures relative change and turns a product of inputs into a sum, so it hides multiplicative interactions; the count scale measures absolute change and shows them. Both are reported.
- **Groups.** Groups of columns are supported. When the calibrated parameters are sampled jointly from a posterior, they will enter as one group, which keeps the indices valid for correlated inputs inside the group.
- **Screening.** Morris (1991) elementary effects on a 4-level grid, summarised by μ* (Campolongo, Cariboni and Saltelli 2007) and σ.
- **Validation.** On the Ishigami function, every analytic index lies inside its 95% bootstrap interval at N = 2¹⁴, with absolute errors below 0.02. Morris recovers the exact effects of a linear function and separates linear, non-linear and interacting inputs (`tests/test_sensitivity.py`).

The study runs separately under each collision outcome rule. The rule changes outcomes by a large factor, and it is a modelling choice rather than an uncertain parameter, so it is compared directly instead of entering as an input (`scripts/sobol_projection.py`).

## 15. Hindcast

`hindcast.py` runs the model from 1957 to 2025. Forcing is taken from the catalogue, year by year:

- **Payloads** launched into LEO, binned by their current orbit if still in orbit, otherwise by GCAT's early-operations orbit.
- **Rocket stages,** by GCAT's orbit.
- **Debris and mission-related objects,** injected at their separation dates and early-operations altitudes. The exception is fragments of breakups with fewer than 50 catalogued pieces, which the explosion rate stands for.
- **Solar activity:** density varies as s (F10.7 / mean F10.7)^k with the yearly mean observed F10.7.
- **Disposal fraction:** moves linearly from a historical value (to 2000) to a recent one (from 2015).
- **Explosion rate:** here it stands only for breakups with fewer than 50 catalogued pieces, whose fragments are not injected: 41.5 a year in 1970-1989, 26.1 in 1990-2005 and 42.5 in 2006-2025. With 238.9 fragments per explosion and the derelicts of a run at mid-range inputs, that is ε = 1.9×10⁻⁴, 5.8×10⁻⁵ and 7.5×10⁻⁵, so the hindcast range is 4×10⁻⁵ to 2×10⁻⁴, not the projection's.

`scripts/hindcast_prior.py` samples the input ranges (`hindcast.HINDCAST_INPUTS`) and compares year-end LEO stocks with GCAT's. Collisions on top of the injected debris double-count the one catalogued accidental collision, which is in the injected forcing. The expected number of modelled collisions before 2025 is small, so the effect is minor.

## 16. Calibration to the catalogue history

`calibration.py` fits the hindcast's inputs to the catalogue's yearly flows in 1957-2010 and keeps 2011-2025 for checking. `scripts/calibrate_hindcast.py` runs it.

**Objects left out.** Objects that stayed in orbit less than a year are removed from the forcing, the observed flows and the observed stocks alike. The model holds operating satellites drag-free and places every object at its mean altitude, so a satellite or stage that reenters within months of launch is held for years instead. Such objects are most payloads and rocket stages that decayed before 1990 (crewed flights, short reconnaissance missions, stages left in low orbits), and they barely touch the year-end stocks.

**Data.** Three series from GCAT, selected as the forcing is (`hindcast.observed_flows`):

| Series | Model counterpart | What it informs | Bins |
|---|---|---|---|
| Rocket stages leaving orbit | Stages leaving the lowest shell, from a linear tracer of rocket stages with the derelicts' drag and explosion loss | B_D times density, and the density's response to F10.7 | 5 years, 1961-2010 |
| Debris leaving orbit (forced debris, and fragments of small breakups) | N leaving the lowest shell | B_N times density, and the response to F10.7 | 5 years, 1961-2010 |
| Fragments of small breakups created | ε D times fragments per explosion, accumulated | ε times fragments per breakup | 1 year, 1991-2010 |

- **Why flows.** A breakup raises every later year's stock, so yearly stocks are strongly correlated and a likelihood that treats them as independent is overconfident. Decays and new fragments in successive years are much closer to independent.
- **Why 5-year bins for decays.** Fragments of low breakups decay within one or two years of the event. At its mean altitude, a fragment decays later than one with a low perigee, so the model misses the year of these decays but not their number. Year by year, that timing error dominated the likelihood and pulled the fit towards weak drag. Summed over 5 years, the totals and the solar-cycle swing remain. Five years is about half a solar cycle.
- **Why small breakups only from 1991.** The model's explosion rate per derelict is constant. The catalogue's rate fell about threefold after 1990 (§15), so one rate cannot fit both eras, and the projection needs the recent one.
- **Payload decays** are not fitted, because operating satellites are drag-free in the model. They are compared with the fit instead.

**Likelihood.** Each binned count k is negative binomial with mean μ, the model's binned flow (floored at 0.01), and variance μ + μ²/φ. There is one dispersion φ per series, log-uniform on 0.3-1000. Bins and series are treated as independent.

**Priors and parametrisation.** The eleven hindcast inputs are uniform on their ranges (§15, `hindcast.HINDCAST_INPUTS`), with one exception: the F10.7 exponent k is widened from 0.5-1.5 to 0.5-3.0. A first fit pressed against 1.5. The yearly mean F10.7 changes by about a factor of 2.5 over a cycle, while density at the altitudes where objects decay changes by roughly an order of magnitude, which needs k of about 2-3. The widening was made after looking at the data, and the README says so. The sampler works on z = logit(u), with u the position in the range; the log prior is Σ log(u (1 − u)).

**Sampler.** Delayed-rejection adaptive Metropolis (Haario et al. 2001, 2006), written in `mcmc.py`:
- the proposal covariance is 2.38²/d times the chain covariance;
- a second stage at 0.2 times the step follows a rejection.

It is validated on:
- a correlated Gaussian and the twisted-Gaussian ("banana") target, with known moments;
- invariance of N(0, 1) under the fixed-proposal two-stage kernel;
- interval coverage on 60 synthetic negative-binomial decay data sets (`tests/test_mcmc.py`, `tests/test_calibration.py`).

Independent chains start from prior draws. The first half of each is warm-up. Convergence is checked by split R-hat and the effective sample size (Gelman et al. 2013).

**Identifiability.** For each input, the variance ratio is the posterior over the prior variance of its position u in the range; the prior variance is 1/12.
- Near 1: the history adds nothing to the range.
- Near 0: the history fixes the input.

The same ratio is reported, on the log scale, for the products the data see: B_N × density, B_D × density, and ε × fragments per breakup.

**Carrying the fit to the projection** (`scripts/sobol_posterior.py`). The fitted fragments per breakup, both ballistic coefficients and the density are correlated in the posterior. They enter the projection's Saltelli design as one group, drawn jointly from posterior draws; the other inputs keep their ranges. Group indices are valid because the group is independent of the rest (§14). Two links connect the hindcast's parameters to the projection's:

- **Density.** The hindcast's density factor is s (F/F̄)^k; the projection's is s′ (1 + A cos(...)), whose long-run mean is s′. With the long-run means matched, s′ = s × mean₁₉₅₇₋₂₀₂₅ (F/F̄)^k.
- **Explosions.** The projection's explosion range (§13) was derived from catalogued fragment production with the breakup model's count per explosion. So the rate used is that range divided by the fragments-per-breakup multiplier, which keeps the catalogued production fixed.

The same design is run with the group drawn from its prior ranges. That separates what the fit changes from what the grouping and the explosion link change.

## References

Keys refer to `docs/references.bib`.

- D'Ambrosio, Lifson and Linares 2022 (`dambrosio2022capacity`)
- Johnson, Krisko, Liou and Anz-Meador 2001 (`johnson2001breakup`, original not read)
- Kessler and Cour-Palais 1978 (`kessler1978`, not yet verified)
- Krisko 2011 (`krisko2011breakup`)
- NIMA TR8350.2 2000 (`nima2000wgs84`, not yet verified)
- Vallado 2013 (`vallado2013`, via the transcription named in Section 5)
- Behera, Gopalan and Honnappa 2026 (`behera2026stochastic`); Choi, Dhara and Honnappa 2026 (`choi2026narrow`)
- Saltelli et al. 2010 (`saltelli2010`); Jansen 1999 (`jansen1999`); Morris 1991 (`morris1991`); Campolongo, Cariboni and Saltelli 2007 (`campolongo2007`); Ishigami and Homma 1990 (`ishigami1990`), all not yet verified
- Chandramouli and Shockley 2025 (`chandramouli2025das`); Somma, Lewis and Colombo 2018 (`somma2018launch`, not yet verified); Dolado-Pérez, Revelin and Di-Costanzo 2015 (`dolado2015sensitivity`); Ashley et al. 2024 (`ashley2024parameters`); Gopalan and Honnappa 2026 (`gopalan2026gravity`)
- Haario, Saksman and Tamminen 2001 (`haario2001am`); Haario, Laine, Mira and Saksman 2006 (`haario2006dram`); Gelman et al. 2013 (`gelman2013bda`), all not yet verified
- ESA Space Debris Office 2026 (`esa2026environment`); NASA Orbital Debris Quarterly News 30(3) 2026 (`odqn2026v30i3`); McDowell GCAT (`mcdowell2020gcat`) and constellation statistics (`mcdowell2026constellations`)
