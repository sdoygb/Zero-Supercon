"""Replay archived EPW power iterations and diagonalize the *same* matrices.

This diagnostic is separate from the positive-frequency ME model in compare.py.
See README.md for source equations, parameter checks and data attribution.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
KB = 1000 * 1.380649e-23 / 1.602176634e-19  # meV/K


def matrices(energy, density, temperature):
    """Reconstruct EPW's 2N-1 signed grid, including its unmatched last frequency."""
    step = 2 * np.pi * KB * temperature
    n = int(500.0 / step + 0.5)  # wscut = 0.5 eV
    m = np.arange(1 - n, n)
    weights = 2 * density / np.arange(1, len(energy) + 1)
    transfers = np.arange(len(m)) * step
    q = np.einsum("ij,j->i", 1 / (1 + (transfers[:, None] / energy) ** 2), weights)
    interaction = q[np.abs(m[:, None] - m)]
    signs = np.sign(2 * m + 1)
    h = interaction - 0.13  # muc
    h[np.diag_indices_from(h)] -= signs * np.einsum("ij,j->i", interaction, signs)
    d = np.abs(2 * m + 1)
    # A = H D^-1 and B = D^-1/2 A D^1/2 have the same eigenvalues.
    return h / d, h / np.sqrt(np.outer(d, d))


def power(a, tol=0.01):
    """The archived residual test, initial vector and nsiter=500 counter."""
    y = np.ones(len(a))
    for iteration in range(2, 501):
        x = y / np.linalg.norm(y)
        y = np.einsum("ij,j->i", a, x)
        value = x @ y
        if np.linalg.norm(y - value * x) < tol:
            return value, iteration
    raise ArithmeticError("Power iteration reached nsiter")


def crossing(values):
    """Return the single downward crossing on a consecutive grid starting at 1 K."""
    if len(values) < 2 or not np.isfinite(values).all():
        return None
    above = values >= 1
    if not above[0] or above[-1] or np.count_nonzero(np.diff(above)) != 1:
        return None
    j = above.sum()
    return j + (values[j - 1] - 1) / (values[j - 1] - values[j])


def audit(item):
    row, spectrum, stored = item
    uid = row["workflow"]
    points = []
    for temp, val in enumerate(stored, start=1):
        a, b = matrices(*spectrum.T, temp)
        estimate, iterations = power(a)
        eigen = np.linalg.eigvalsh(b)
        points.append(
            dict(
                workflow=uid,
                T_K=temp,
                archived=val,
                power=estimate,
                iterations=iterations,
                smallest=eigen[0],
                largest=eigen[-1],
            )
        )
    largest = np.array([p["largest"] for p in points])
    diff = max(abs(p["power"] - p["archived"]) for p in points)
    if diff > 1e-6:
        raise ValueError("Power replay differs from archive " + uid)
    tc = crossing(largest)
    summary = dict(
        workflow=uid,
        cell=row["cell"],
        trace=row["trace"],
        samples=len(stored),
        max_power_error=f"{diff:.3e}",
        negative_with_largest_above_one=int(((stored < 0) & (largest > 1)).sum()),
        direct_K="" if tc is None else f"{tc:.6f}",
        direct_minus_archive_K=""
        if tc is None
        else f"{tc - float(row['archive_Tc_K']):.6f}",
        last_positive_K="",
        power_tol_1e_6="",
        largest_at_last_positive="",
    )
    if row["trace"] == "check":
        # Vary only the residual threshold at the last positive point before the jump.
        (j,) = np.flatnonzero((stored[:-1] > 1) & (stored[1:] < 0))
        a, _ = matrices(*spectrum.T, j + 1)
        strict, _ = power(a, tol=1e-6)
        summary.update(
            last_positive_K=j + 1,
            power_tol_1e_6=f"{strict:.7f}",
            largest_at_last_positive=f"{largest[j]:.7f}",
        )
    return summary, points


def inputs():
    with (HERE / "screen.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["parameters_present"] == "1"]
    with np.load(HERE / "spectra.npz") as panel, np.load(HERE / "replay.npz") as data:
        for row in rows:
            uid = row["workflow"]
            spectrum = panel[uid][:, :2] if uid in panel else data[uid + "_control"]
            yield row, spectrum, data[uid]


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--out", type=Path, default=HERE / "replay.csv")
    parser.add_argument("--points", type=Path, help="Also write individual eigenvalues")
    args = parser.parse_args()
    if args.jobs == 1:
        results = list(map(audit, inputs()))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(audit, inputs()))
    rows = [summary for summary, _ in results]
    points = [point for _, samples in results for point in samples]
    write(args.out, rows)
    if args.points:
        write(args.points, points)
    print(f"{len(rows)} workflows, {len(points)} temperatures")
    print(
        "Negative samples with largest > 1:",
        sum(r["negative_with_largest_above_one"] for r in rows),
    )


if __name__ == "__main__":
    main()
