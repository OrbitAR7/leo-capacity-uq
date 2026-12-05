# leo-capacity-uq

A multi-shell source-sink model of the low Earth orbit population, fitted to the public satellite catalogue, with a global sensitivity analysis of its long-term predictions.

## Problems

Which assumptions control long-term predictions of the LEO debris population: fragment counts, drag and solar activity, post-mission disposal, or collision avoidance? How well-defined is the runaway threshold, and how uncertain is it once the model is fitted to the catalogue history? Which parameters can that history identify at all?

The repository is under construction. Findings will be added here as they are produced and checked.

## Model

A three-species (active satellites, derelicts, tracked fragments) rate-equation model on 36 altitude shells from 200 to 2000 km, with drag from a static exponential atmosphere, collisions at kinetic-gas rates and fragment counts from the NASA standard breakup model. Every equation, constant and source is in [docs/models.md](docs/models.md), which also compares the model with the published MOCAT-3 capacity results (`python scripts/compare_mocat3.py`, about 25 s; output in [results/mocat3_comparison.md](results/mocat3_comparison.md)).

## Data

Three public files, none of which needs an account. They are listed with source, size, SHA-256 and retrieval time in [data/MANIFEST.md](data/MANIFEST.md), and are not committed.

```bash
python scripts/fetch_data.py --verify
```

- Satellite catalogue from CelesTrak (<https://celestrak.org>), used under the CelesTrak usage policy.
- Data from GCAT (J. McDowell, planet4589.org/space/gcat): McDowell, Jonathan C., 2020. General Catalog of Artificial Space Objects, Release 1.8.9, <https://planet4589.org/space/gcat>. Licensed CC-BY-4.0.
- Daily space-weather indices compiled by CelesTrak from GFZ Potsdam, SIDC, NRCan and NOAA SWPC.

Both catalogues and the space-weather file are replaced at the same URL as they are updated, so the manifest pins the snapshot used here. A fresh download will not match it.

## Install and test

Python 3.11 or later.

```bash
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps -e .
python -m pytest
```

The default run is the fast suite. Long-running tests are marked `slow` and run with `python -m pytest -m slow`.

## Licence

MIT for the code. The data files keep their providers' terms, listed in the manifest.
