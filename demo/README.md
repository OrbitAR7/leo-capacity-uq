# Browser demo

An interactive page for the projection model of this repository, served at
<https://orbitar7.github.io/leo-capacity-uq/>. It runs a TypeScript port of the
model's right-hand side and Jacobian (`src/model/`) with a stiff Rosenbrock
solver, in a web worker. The page shows:

- the population on a globe (CesiumJS with its offline Natural Earth imagery,
  loaded only when the globe scrolls into view), one dot per ten objects in
  each 50 km shell, on orbits whose inclinations are drawn from the catalogue
  for that shell and species;
- the catalogue history, the fitted hindcast and the projection with its
  spread over the drag draws;
- fragment density by altitude and year;
- the study's Sobol' total indices for the current drag inputs.

## Data

Everything the page shows comes from the Python package or from `results/`,
exported by

```bash
python scripts/export_demo_data.py
```

which writes `src/data/model.json` (shell grid, atmosphere table, species,
end-2025 population, launch rates, input ranges from `priors.py`, drag draws
from the posterior and from the ranges, catalogue history and the fitted
hindcast band, the Sobol' indices of `results/sobol_posterior.csv`, and the
catalogued inclinations by shell and species) and `tests/fixtures/golden.json` (reference projections from
the Python model with scipy's Radau at rtol 1e-10). The export needs the
downloaded catalogues and the calibration chains in `results/cache/`; the
demo does not.

## Checks

- `npm test` compares the TypeScript model, at the tolerances the page uses,
  with the reference runs: every yearly species total and band count within
  a relative 1e-3, the runaway flag, and the runaway time within a year. It
  also checks the Jacobian against finite differences and the two solvers
  against each other.
- `python -m pytest tests/test_demo_export.py` (from the repository root)
  checks that the exported data still match the package and reruns three
  reference cases with it.

The `Demo` workflow runs the tests, lints and builds the page, and deploys
`dist/` to GitHub Pages on every push to `main` that changes `demo/`.

## Develop

```bash
npm ci
npm run dev
```
