# leo-capacity-uq

Long-term forecasts of debris in low Earth orbit (LEO) rest on poorly known inputs, such as how many fragments a breakup makes, how strong drag is and how reliably dead satellites are removed. This project asks which inputs drive the uncertainty of a 100-year forecast, and how much the history of the public satellite catalogue can pin them down.

**[Live demo](https://orbitar7.github.io/leo-capacity-uq/)**: run the projection in your browser, move the inputs over their study ranges, switch the collision rule and add a launch fleet ([demo/](demo/)). The long version of this page, with every result and caveat, is [docs/study.md](docs/study.md).

## Findings

Here N is the number of fragments of 10 cm or more in LEO. Inputs are ranked by their Sobol' total index on log10(1 + N): the share of the forecast's variance that involves an input, alone or together with others. All forecasts hold launches at the 2021-2025 average.

- **Before fitting, fragments per breakup matters most.** For all fragments at 100 years its total index is 0.56 (95% interval 0.53-0.59), ahead of the explosion rate at 0.23 (0.21-0.24). Drag inputs lead below 700 km. Several input ranges are assumptions, so the ranking also reflects what is not yet known.
- **The catalogue history pins down drag, but not the breakup or policy inputs.** Fitted to the catalogue's decays and small-breakup fragments of 1957-2010, fragment ballistic coefficient (how strongly drag acts on a fragment) times air density is 0.29 m²/kg (90%: 0.18-0.37), near the top of its range. Fragments per breakup, the explosion rate, disposal, collision avoidance and satellite lifetime keep 69-96% of their prior variance; only the product of the two breakup inputs is constrained. The fitted drag also absorbs model error, so it is not a measurement.
- **On years the fit never saw, the model does much better but still runs high.** Fitted up to 2010 and given the actual launches, large breakups and solar activity after that, it puts the 2025 debris count at 11,200 (90%: 10,100-13,500). The catalogue has 9,981 that stayed in orbit at least a year, and before fitting the model gave 16,400.
- **After fitting, the explosion rate and disposal lead.** For all fragments, the explosion rate is first at 100 years (total index 0.61) and disposal of large-constellation satellites at 200 years (0.49). Part of this is not the fit: this second study also ties explosion fragments to the number catalogued, which alone puts the explosion rate first at 100 years. What the fit does is shift weight from drag and breakup inputs to disposal.

![Sobol' total indices by altitude band](results/figures/sobol_total_by_band.png)

*Which inputs drive the uncertainty of the fragment count at 100 years, before fitting, in five altitude bands. Further right means more influence. Bars are 95% intervals; the two colours are two rules for what a collision does.*

## How it works

- **Model.** A source-sink model: it counts active satellites, dead intact objects and fragments in 36 altitude shells from 200 to 2000 km. Launches and breakups add objects; drag and end-of-life disposal remove them. Collision fragment counts come from the NASA standard breakup model. Every equation and source is in [docs/models.md](docs/models.md).
- **Data.** The CelesTrak and GCAT satellite catalogues and daily solar activity indices.
- **Sensitivity.** Eleven uncertain inputs on [stated ranges](src/leo_capacity_uq/priors.py). Three ranges come from data and the rest are assumed. Projections run 200 years from the end-2025 catalogue, and the indices come from 26,624 model runs.
- **Fit.** Markov-chain Monte Carlo, with a sampler written here, on rocket-stage and debris decays of 1957-2010 and small-breakup fragments of 1991-2010. The sensitivity study is then repeated with the fitted drag and breakup values, drawn together from the posterior (the values the fit leaves plausible).

## How it was checked

- **Held-out 2011-2025.** Debris decays fall inside the model's 90% predictive interval in all three 5-year periods (one of three before fitting), rocket-stage decays in two of three, and small-breakup fragments in 13 of 15 years. Intact objects (satellites and rocket stages) come out low: 14,800 against 16,126 in 2025. The year-end counts of 2011-2025 rarely fall inside the model's 90% band, which covers input uncertainty only: 13% of years for debris and none for intact objects.
- **A published model.** With the collision rule and parameters of MOCAT-3 (D'Ambrosio et al. 2022), satellite capacity (the most active satellites that can be held in equilibrium) is within about 20% of theirs and debris within a factor of 1.7, when each shell's satellite count may fall up to 20% short of its collision-free value. Two things match less well: lowest-shell collisions differ by a factor of 3 for reasons not established, and at shortfalls of 35% and 50% the capacity is only 0.71 and 0.54 of theirs ([comparison](results/mocat3_comparison.md)).
- **Catalogue counts** for the end of 2025, the one year checked, agree with ESA's 2026 environment report within 5%, after excluding 485 debris objects not tracked recently. ESA's count of rocket bodies added in 2025 is not reproduced.
- **Tests.** 199 fast tests and 4 slow ones cover known solutions, conservation of objects, the sensitivity estimators and the sampler. They also check the main numbers here against the committed result files.

## Gaps

- Launch rates are held constant in the sensitivity study. Added fleets, such as those in the demo, are single runs outside it.
- Collisions and explosions are expected rates, so individual events are not represented. The runaway threshold analysis is not done yet.
- Objects are simplified: near-circular orbits at mean altitude, and one ballistic coefficient shared by dead satellites and rocket stages.
- After fitting, the model still has too little debris before 1981 and too much after 2010.
- Some calibration choices were made after seeing the data. One widened the range of the exponent that sets how air density follows solar activity, from 0.5-1.5 to 0.5-3.0.
- The fit supports medians and 90% intervals, not tail probabilities.

The full list is in [docs/study.md](docs/study.md#gaps).

## Run it

```bash
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps -e .
python -m pytest                  # fast tests, about 30 s
python scripts/fetch_data.py
python scripts/run_all.py         # every table and figure; the calibration alone takes about an hour
```

The catalogues are updated in place, so a fresh download will not match the snapshot used here. The GCAT snapshot is [archived](https://github.com/OrbitAR7/leo-capacity-uq/releases/tag/gcat-snapshot-2026-12-04); the CelesTrak files are not mirrored.

## Data and licence

Satellite catalogue from [CelesTrak](https://celestrak.org), used under its usage policy. Data from [GCAT](https://planet4589.org/space/gcat) (J. McDowell), licensed CC-BY-4.0. All sources and their terms are in [data/MANIFEST.md](data/MANIFEST.md). The code is MIT licensed.
