"""Compare full Allen-Dynes and linearized isotropic pairing on fixed spectra."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    sys.path.insert(0, str(HERE.parents[1]))

from zero_supercon import allen_dynes  # noqa: E402
from zero_supercon.chain import MEV_TO_K  # noqa: E402


def moments(energy, weights):
    """Discrete d-lambda weights, with energies in meV and both moments in K."""
    lam = weights.sum()
    wlog = np.exp(weights @ np.log(energy) / lam) * MEV_TO_K
    rms = np.sqrt(weights @ (energy**2) / lam) * MEV_TO_K
    return lam, wlog, rms


def debye(lam, log_k, bins=500):
    """Zd022 shape control. d-lambda is proportional to E dE up to a cutoff."""
    u = (np.arange(bins) + 0.5) / bins
    w = lam * u / u.sum()
    # Rescale the discrete log moment exactly, avoiding endpoint mismatch.
    x = u * (log_k / MEV_TO_K) * np.exp(-w @ np.log(u) / lam)
    return x, w


def leading(energy, weights, temp, mu, cutoff):
    """Largest algebraic eigenvalue, using both signs of each Matsubara pair."""
    step = 2 * np.pi * temp / MEV_TO_K
    n = int(np.floor(cutoff / step + 0.5))
    if n < 1:
        raise ValueError("Cutoff below the first frequency")
    i = np.arange(n)
    transfer = np.arange(2 * n) * step
    q = np.einsum("ij,j->i", 1 / (1 + (transfer[:, None] / energy) ** 2), weights)
    same = q[np.abs(i[:, None] - i)]
    opposite = q[i[:, None] + i + 1]
    # d_i = (2i+1) Z_i. Truncate the normal and gap sums at the same energy.
    d = 2 * i + 1 + (same - opposite).sum(axis=1)
    kernel = (same + opposite - 2 * mu) / np.sqrt(np.outer(d, d))
    return np.linalg.eigvalsh(kernel)[-1]


def crossing(grid, values):
    """Interpolate only an isolated downward crossing of +1 inside the scan."""
    above = values >= 1
    if (
        not np.all(np.isfinite(values))
        or not above[0]
        or above[-1]
        or np.count_nonzero(above[1:] != above[:-1]) != 1
    ):
        raise ValueError("No unique downward crossing in temperature scan")
    j = int(above.sum())
    frac = (values[j - 1] - 1) / (values[j - 1] - values[j])
    return grid[j - 1] + frac * (grid[j] - grid[j - 1])


def scan(energy, weights, mu=0.13, cutoff=500.0, step=1.0):
    grid = np.arange(2.0, 64.0 + step / 2, step)
    values = np.array([leading(energy, weights, t, mu, cutoff) for t in grid])
    return crossing(grid, values)


def compare(item):
    uid, cell, spectrum = item
    x, densities = spectrum[:, 0], spectrum[:, 1:]
    # Use the archive's rectangle rule for both methods. x_i = i * dx.
    weights = 2 * densities / np.arange(1, len(x) + 1)[:, None]
    w = weights[:, 0]
    lam, log_k, rms_k = moments(x, w)
    ad = [
        allen_dynes(coupling, g, 0.13, r)
        for coupling, g, r in (moments(x, column) for column in weights.T)
    ]
    me = [scan(x, column) for column in weights.T]
    reference = scan(*debye(lam, log_k))
    # The alternate quadrature gives half weight to the two sampled endpoints.
    trap = w.copy()
    trap[[0, -1]] *= 0.5
    lt, gt, rt = moments(x, trap)
    ad_trap = allen_dynes(lt, gt, 0.13, rt)
    me_trap = scan(x, trap)
    # Illustrative change of Coulomb scale for a 10:1 cutoff ratio.
    mu_ad = 0.13 / (1 + 0.13 * np.log(10.0))
    ad_scaled = allen_dynes(lam, log_k, mu_ad, rms_k)
    return dict(
        workflow=uid,
        cell=cell,
        coupling=lam,
        log_K=log_k,
        rms_K=rms_k,
        McM_K=allen_dynes(lam, log_k, 0.13),
        AD_K=ad[0],
        ME_K=me[0],
        ME_over_AD=me[0] / ad[0],
        ME_Debye_K=reference,
        shape_ratio=me[0] / reference,
        AD_width_span_K=np.ptp(ad),
        ME_width_span_K=np.ptp(me),
        min_ME_over_AD=np.min(np.divide(me, ad)),
        max_ME_over_AD=np.max(np.divide(me, ad)),
        ME_mu010_K=scan(x, w, mu=0.10),
        ME_mu016_K=scan(x, w, mu=0.16),
        ME_half_step_K=scan(x, w, step=0.5),
        ME_cutoff_1eV_K=scan(x, w, cutoff=1000.0),
        trap_lambda=lt,
        ME_trap_K=me_trap,
        AD_trap_K=ad_trap,
        ME_over_AD_trap=me_trap / ad_trap,
        AD_scaled_K=ad_scaled,
        ME_over_AD_scaled=me[0] / ad_scaled,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--out", type=Path, default=HERE / "comparison.csv")
    args = p.parse_args()
    with (HERE / "screen.csv").open() as f:
        cells = {
            r["workflow"]: r["cell"] for r in csv.DictReader(f) if float(r["lambda_first"]) > 1.5
        }
    with np.load(HERE / "spectra.npz", allow_pickle=False) as data:
        if set(cells) != set(data.files):
            raise ValueError("Panel and screening table disagree")
        items = [(uid, cells[uid], data[uid]) for uid in cells]
    if args.jobs == 1:
        rows = list(map(compare, items))
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            rows = list(pool.map(compare, items))
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: v if isinstance(v, str) else f"{v:.6f}" for k, v in row.items()})
    print("Workflows:", len(rows))
    print("ME/AD quartiles:", np.percentile([r["ME_over_AD"] for r in rows], [25, 50, 75]))


if __name__ == "__main__":
    main()
