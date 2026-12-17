# Browser demo

An interactive page for the projection model of this repository, served at
<https://orbitar7.github.io/leo-capacity-uq/>. It runs a TypeScript port of the
model's right-hand side and Jacobian (`src/model/`) with a stiff Rosenbrock
solver, in a web worker, and draws the charts as plain SVG. There are no
runtime dependencies.

## Data

Everything the page shows comes from the Python package or from `results/`,
exported by

```bash
python scripts/export_demo_data.py
```

which writes `src/data/model.json` (shell grid, atmosphere table, species,
end-2025 population, launch rates, input ranges from `priors.py`, drag draws
from the posterior and from the ranges, catalogue history and the fitted
hindcast band) and `tests/fixtures/golden.json` (reference projections from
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
