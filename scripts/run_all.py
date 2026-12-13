#!/usr/bin/env python3
"""Regenerate every result table and figure from the downloaded data.

    python scripts/run_all.py

Steps, in order: data check, catalogue history, MOCAT-3 comparison,
prior-predictive hindcast, sensitivity study under each collision rule,
the wide explosion-rate sensitivity case, paired rule comparison,
calibration to the catalogue history, sensitivity with the fitted inputs,
figures. Stops at the first failing step. Each
script accepts smaller sample sizes for a quick look (see its --help), but
those runs overwrite the result files.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.parse_args(argv)
    steps = [
        ["fetch_data.py", "--verify", "--strict"],
        ["catalogue_history.py"],
        ["compare_mocat3.py"],
        ["hindcast_prior.py"],
        ["sobol_projection.py", "--rule", "breakup_model"],
        ["sobol_projection.py", "--rule", "mocat3"],
        ["sobol_projection.py", "--rule", "breakup_model", "--case", "wide_explosion", "--n", "512"],
        ["compare_rules.py"],
        ["calibrate_hindcast.py"],
        ["sobol_posterior.py"],
        ["make_figures.py"],
    ]
    t_all = time.perf_counter()
    for step in steps:
        t0 = time.perf_counter()
        print(f"== {' '.join(step)}", flush=True)
        done = subprocess.run([sys.executable, str(REPO / "scripts" / step[0]), *step[1:]], cwd=REPO,
                              stdout=subprocess.DEVNULL)
        if done.returncode != 0:
            print(f"   failed with status {done.returncode}", file=sys.stderr)
            return done.returncode
        print(f"   {time.perf_counter() - t0:.0f} s", flush=True)
    print(f"all steps done in {(time.perf_counter() - t_all) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
