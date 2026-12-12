"""Compare matched interpolation meshes for the strong-coupling benchmark."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path

import numpy as np

if __package__:
    from . import compare
    from .mesh_inputs import CONTROL, write_csv
else:
    import compare
    from mesh_inputs import CONTROL, write_csv

HERE = Path(__file__).resolve().parent


def soft_bound(x, density, sigma, cutoff=1.0, err=5.1e-8):
    """Lower bound on sub-cutoff bin weight supplied by sub-cutoff centers.

    For any positive Gaussian centered at or above c, the ratio of its
    value at E_i to that at the last sub-cutoff bin b is at most
    exp(-((c-E_i)^2 - (c-b)^2)/sigma^2). Allow for printed precision.
    """
    if not np.any(x < cutoff) or np.min(abs(x - cutoff)) <= err:
        raise ValueError("Cutoff not resolved on this grid")
    e = x[x < cutoff]
    values = density[: len(e)]
    coeff = 2 / np.arange(1, len(e) + 1)
    gap = np.maximum(0, (cutoff - e - err) ** 2 - (cutoff - e[-1] + err) ** 2)
    leakage = (values[-1] + err) * np.exp(-gap / (sigma + err) ** 2)
    lower = np.sum(coeff * np.maximum(0, values - err - leakage))
    return lower / np.sum(coeff * (values + err))


def inputs():
    with (
        (HERE / "meshes.csv").open() as f,
        np.load(HERE / "spectra.npz") as panel,
        np.load(HERE / "meshes.npz") as extra,
    ):
        for r in csv.DictReader(f):
            if r["role"] not in ("matched", "final"):
                continue
            uid = r["workflow"]
            if uid in panel and r["role"] == "final":
                spectrum = panel[uid]
            else:
                spectrum = extra[r["calculation"]]
            yield r, spectrum


def evaluate(item):
    r, spectrum = item
    x = spectrum[:, 0]
    weights = 2 * spectrum[:, 1:] / np.arange(1, len(x) + 1)[:, None]
    w = weights[:, 0]
    lam, log_k, rms = compare.moments(x, w)
    np.testing.assert_allclose(
        compare.allen_dynes(lam, log_k, 0.13), float(r["epw_K"]), atol=1e-6, rtol=0
    )
    ad = compare.allen_dynes(lam, log_k, 0.13, rms)
    me = np.array([compare.scan(x, column) for column in weights.T])
    # Diagnostic deletion of broadened tails below eps_acustic = 1 cm^-1.
    keep = x >= 0.1239841984
    cut_l, cut_g, cut_r = compare.moments(x[keep], w[keep])
    cut_ad = compare.allen_dynes(cut_l, cut_g, 0.13, cut_r)
    cut_me = compare.scan(x[keep], w[keep])
    results = dict(
        workflow=r["workflow"],
        cell=r["cell"],
        mesh=r["mesh"],
        epw_K=r["epw_K"],
        direct_lambda=r["direct_lambda"],
        integrated_lambda=lam,
        lambda_below_1meV=w[x < 1].sum(),
        min_soft_share=soft_bound(x, spectrum[:, 1], float(r["width_meV"])),
        log_K=log_k,
        AD_K=ad,
        ME_K=me[0],
        ME_over_AD=me[0] / ad,
        ME_half_step_K=compare.scan(x, w, step=0.5),
        ME_without_tail_K=cut_me,
        AD_without_tail_K=cut_ad,
    )
    return results, me


def summarize(results):
    groups = defaultdict(list)
    for row, me in results:
        groups[row["workflow"]].append((row, me))
    pairs = []
    for uid, group in groups.items():
        if len(group) < 2 or uid == CONTROL:
            continue
        (prev, a), (last, b) = group[-2:]
        delta = abs(float(last["epw_K"]) - float(prev["epw_K"]))
        shifts = np.abs(b - a)
        pairs.append(
            dict(
                workflow=uid,
                cell=last["cell"],
                previous=prev["mesh"],
                final=last["mesh"],
                delta_epw_K=delta,
                delta_ME_K=shifts[0],
                delta_ME_half_step_K=abs(
                    last["ME_half_step_K"] - prev["ME_half_step_K"]
                ),
                min_delta_ME_K=shifts.min(),
                max_delta_ME_K=shifts.max(),
            )
        )
    return pairs


def rounded(rows):
    return [
        {k: v if isinstance(v, str) else f"{v:.8f}" for k, v in row.items()}
        for row in rows
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    if args.jobs == 1:
        results = list(map(evaluate, inputs()))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(evaluate, inputs()))
    pairs = summarize(results)
    args.out.mkdir(exist_ok=True, parents=True)
    write_csv(args.out / "mesh_results.csv", rounded(row for row, _ in results))
    write_csv(args.out / "mesh_pairs.csv", rounded(pairs))
    print("Matched spectra including indium control:", len(results))
    print("Panel workflows with comparable meshes:", len(pairs))
    passed = [p for p in pairs if p["delta_epw_K"] < 0.5]
    print("EPW changes below 0.5 K:", len(passed))
    print(
        "Among those, ME changes of 0.5 K or more:",
        sum(p["delta_ME_K"] >= 0.5 for p in passed),
    )


if __name__ == "__main__":
    main()
