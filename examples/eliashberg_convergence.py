"""Check Matsubara coverage and convergence for the 184 Zd022 comparison rows.

Run from a source checkout. This is a numerical replay around known model
temperatures, including the paper's bin filtering, not a predictive benchmark.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from zero_supercon import eliashberg_scan  # noqa: E402
from zero_supercon.chain import MEV_TO_K  # noqa: E402


def refine(x, y, reference, n):
    lo, hi = 0.8 * reference, 1.25 * reference
    for _ in range(6):
        temperatures = np.linspace(lo, hi, 5)
        scan = eliashberg_scan(x, y, temperatures, mu_star=0.10, n_matsubara=n)
        if scan.Tc_K is None:
            raise ValueError("No single crossing near the reference temperature")
        j = np.flatnonzero(scan.eigenvalues < 1)[0]
        if scan.eigenvalues[j - 1] == 1:
            break
        lo, hi = temperatures[j - 1 : j + 1]
    return scan.Tc_K


def compare(item):
    row, record = item
    x = np.asarray(record["a2F_original_x"], dtype=float)
    y = np.asarray(record["a2F_original_y"], dtype=float)
    # Replicate papers/src/eliashberg_clean.py only for this comparison.
    # The package solver itself rejects invalid bins.
    keep = (x > 0) & (y >= 0) & np.isfinite(x) & np.isfinite(y)
    x, y = x[keep], y[keep]
    ref = row["Tc_full"]
    scale = 10 * x[-1] * MEV_TO_K / np.pi
    # The first omitted negative frequency has magnitude (2N+1) pi k_B T.
    n = max(150, math.ceil((scale / (0.8 * ref) - 1) / 2))
    return dict(
        jid=row["jid"],
        dropped=int((~keep).sum()),
        reference_K=ref,
        window_ratio=scale / (301 * ref),
        N=n,
        paired_N_K=refine(x, y, ref, n),
        paired_2N_K=refine(x, y, ref, 2 * n),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--out", type=Path, default=Path("convergence.csv"))
    args = p.parse_args()
    data = json.loads((ROOT / "data/jarvis_supercon.json").read_text())
    records = {r["jid"]: r for r in data}
    clean = json.loads((ROOT / "papers/data/eliashberg_clean.json").read_text())
    cases = [
        (r, records[r["jid"]])
        for r in clean["rows"]
        if r["Tc_AD"] > 1 and r["shape_effect"] and 0.05 < r["ratio"] < 20
    ]
    if args.jobs == 1:
        rows = list(map(compare, cases))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(compare, cases))
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for short in (True, False):
        subset = [r for r in rows if (r["window_ratio"] > 1) == short]
        print("Cutoff exceeds first omitted frequency:", short, "rows:", len(subset))
        for key in ("reference_K", "paired_N_K"):
            diffs = [abs(r["paired_2N_K"] / r[key] - 1) for r in subset]
            print(
                f"Median absolute change from {key} to 2N: {100 * np.median(diffs):.3f}%"
            )


if __name__ == "__main__":
    main()
