"""Test whether all Gaussian centers can be above a proposed energy floor."""

import csv
from itertools import product
import json
import zipfile

import numpy as np

if __package__:
    from . import reconstruct as rd
else:
    import reconstruct as rd

# Exploratory tests. Coefficients of B in ascending order, held fixed for
# verification. Any real B is valid since the test uses its square.
TESTS = {
    "CuTe2": (
        0.19,
        [
            1.0,
            -0.4621654819183019,
            0.06056827857050421,
            -0.0026198643193802193,
            2.538586045752492e-05,
            1.610044000843428e-07,
        ],
    ),
    "In": (
        0.17,
        [
            1.0,
            -0.18916905356235686,
            -0.02174320697390464,
            0.00445354046149728,
            -0.00016894280138481368,
            1.5826690916332083e-06,
        ],
    ),
}


def margin(x, y, width, floor, b, err=5.1e-8):
    """Lower estimate for the polynomial test, including display uncertainty."""
    bins = 1 + 2 * np.arange(2 * len(b))
    d = x[-1] / len(x)
    np.testing.assert_allclose(x, d * np.arange(1, len(x) + 1), atol=2 * err, rtol=0)
    y = y[bins - 1]
    square = np.convolve(b, b)
    # The unscaled coefficients p_j depend affinely on A = exp(4 da/s²).
    # At fixed transformed readings the worst case lies at one endpoint.
    lo, hi = (x[-1] - err) / len(x), (x[-1] + err) / len(x)
    small, large = width - err, width + err
    u_low = np.maximum(0, y - err) * np.exp((bins**2 - 1) * (lo / large) ** 2)
    u_high = (y + err) * np.exp((bins**2 - 1) * (hi / small) ** 2)
    scale = np.exp((bins**2 - 1) * (d / width) ** 2)
    p = np.convolve([np.exp(4 * d * floor / width**2), -1], square)
    norm = np.sum(abs(p) * scale)
    estimates = []
    for a in (np.exp(4 * lo * floor / large**2), np.exp(4 * hi * floor / small**2)):
        coeff = np.convolve([a, -1], square)
        estimates.append(np.sum(np.where(coeff >= 0, u_low, u_high) * coeff))
    return np.dot(p * scale, y) / norm, min(estimates) / norm


def clearance(data, mesh, q, r, grid, w2, cutoff, floor):
    """Distance from the real-mode interval in units of matrix print error."""
    lines = data["dynamical-matrix-1"].splitlines()
    ntypes, nat = map(int, lines[2].split()[:2])
    mass = [float(line.split()[-1]) for line in lines[7 : 7 + ntypes]]
    masses = np.repeat(
        [
            mass[int(line.split()[1]) - 1]
            for line in lines[7 + ntypes : 7 + ntypes + nat]
        ],
        3,
    )

    def error(l1):
        # Frobenius bound on mass-scaled entries plus the Gamma on-site
        # correction, constant in q. Both terms in squared meV.
        return (
            rd.RYMEV**2
            * np.sqrt(2)
            * 5e-9
            * (l1 * np.sum(1 / masses) + 3 * nat / masses.min())
        )

    distance = np.maximum(cutoff**2 - w2, w2 - floor**2)
    # Parseval gives ||K||_1 <= sqrt(N). Evaluate the actual kernel near
    # the boundary, using that coarser bound for more distant eigenvalues.
    broad = error(np.sqrt(len(q)))
    near = np.min(distance, axis=1) <= 3 * broad
    ratios = np.min(distance, axis=1) / broad
    if np.any(near):
        _, ix, count = np.unique(
            r % mesh, axis=0, return_inverse=True, return_counts=True
        )
        phase = (
            np.exp(-2j * np.pi * (np.einsum("ij,kj->ik", r, q)))
            / count[ix.ravel(), None]
            / len(q)
        )
        wave = np.exp(2j * np.pi * np.einsum("ij,kj->ik", grid[near], r))
        kernel = np.einsum("ij,jk->ik", wave, phase)
        np.testing.assert_allclose(kernel.sum(axis=1), 1, atol=1e-12, rtol=0)
        ratios[near] = np.min(distance[near], axis=1) / error(abs(kernel).sum(axis=1))
    return ratios.min()


def check(name, case, data, row, xy):
    floor, b = TESTS[name]
    assert row["calculation"] == case["interpolation_job"]
    assert row["mesh"] == "x".join(map(str, case["mesh"]))
    assert row["version"] == case["interpolation_version"] == "5.4"
    cell, mesh, q, mat, _, _ = rd.read_dyn(data)
    r, fc = rd.wigner(cell, mesh, q, mat)
    dims = case["mesh"]
    indices = np.array(list(product(*(range(n) for n in dims))))
    w2 = rd.spectrum(indices / dims, r, fc) * rd.RYMEV**2
    cutoff = case["eps_acustic_cm1"] * rd.RYMEV / rd.CM1
    first = np.sqrt(w2[w2 > cutoff**2].min())
    gap = clearance(data, mesh, q, r, indices / dims, w2, cutoff, floor)
    assert gap > 1
    reflected = np.count_nonzero((-w2 > cutoff**2) & (-w2 < floor**2))
    assert cutoff < floor < first and floor**2 < rd.EPS8 * rd.RYMEV**2
    nominal, lower = margin(xy[:, 0], xy[:, 1], float(row["width_meV"]), floor, b)
    assert lower > 0 and reflected > 0
    return dict(
        case=name,
        first_real_meV=f"{first:.7f}",
        test_meV=f"{floor:.2f}",
        clearance_factor=f"{gap:.5f}",
        reflected_below_test=reflected,
        nominal=f"{nominal:.7e}",
        lower=f"{lower:.7e}",
    )


def run():
    cases = json.loads((rd.ROOT / "manifest.json").read_text())
    with (rd.ROOT.parent / "meshes.csv").open() as f:
        final = {r["workflow"]: r for r in csv.DictReader(f) if r["role"] == "final"}
    results = []
    with (
        zipfile.ZipFile(rd.ROOT / "phonons.zip") as z,
        np.load(rd.ROOT.parent / "spectra.npz") as spectra,
    ):
        for name in TESTS:
            c = cases[name]
            uid = c["workflow"]
            results.append(check(name, c, rd.inputs(z, c), final[uid], spectra[uid]))
    return results


if __name__ == "__main__":
    results = run()
    with (rd.ROOT / "support.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for result in results:
        print(result)
