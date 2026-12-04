# Data manifest

External files used by this repository. They are not committed. `python scripts/fetch_data.py` downloads the missing ones, and `python scripts/fetch_data.py --verify` checks the size and SHA-256 of every file present against `data/manifest.json`. Set `LEO_CAPACITY_UQ_DATA` to use another data directory.

| Name | URL | Size (bytes) | SHA-256 | Retrieved (UTC) | Purpose |
|---|---|---|---|---|---|
| `celestrak_satcat.csv` | <https://celestrak.org/pub/satcat.csv> | 6,816,259 | `7b80d351a7a129d7726c24d5286d1f1cb7a6853193f906f7a5885a28b34786cc` | 2026-12-04T17:39Z | Satellite catalogue: launch and decay dates, object type, international designator, last available orbit |
| `gcat_satcat.tsv` | <https://planet4589.org/space/gcat/tsv/cat/satcat.tsv> | 19,299,851 | `321aba7a3a42ba8ab6cddf3000d08599ec6ddda6c1acf02fc235424b9da094aa` | 2026-12-04T17:39Z | Second, independently compiled catalogue: launch and reentry dates, detailed object type, orbit during early operations |
| `SW-All.csv` | <https://celestrak.org/SpaceData/SW-All.csv> | 2,896,382 | `ea9b30e786f3659a42856231bdf7ceb88453003244ede33f7c29a4559573345a` | 2026-12-04T17:39Z | Daily observed F10.7 solar flux since 1957-10-01, with predicted values for the coming cycle |

## Providers, terms and citations

- `celestrak_satcat.csv`: CelesTrak (T.S. Kelso). No licence or attribution requirement stated. Access is governed by the CelesTrak usage policy (updated 2026-11-16): download only once per update, request compressed transfer, stop on any non-200 response.
- `gcat_satcat.tsv`: Jonathan McDowell, GCAT. CC-BY-4.0 (https://creativecommons.org/licenses/by/4.0); free use with citation Requested citation: McDowell, Jonathan C., 2020. General Catalog of Artificial Space Objects, Release 1.8.9, https://planet4589.org/space/gcat.
- `SW-All.csv`: CelesTrak compilation of GFZ Potsdam, SIDC, NRCan (Penticton), NOAA SWPC and NASA data. No licence or attribution requirement stated. CelesTrak usage policy as above; the policy prefers SW-Last5Years.csv, but the full history from 1957 is needed here, so the full file is downloaded once.

## Snapshots

All three providers replace their files at the same URL (the catalogues daily, the space-weather file every few hours). The sizes and digests above pin the snapshot this repository was run on, so a new download will not verify. The script then deletes the new download and reports the mismatch instead of overwriting the recorded snapshot. Results are reproducible only with the recorded snapshot.
