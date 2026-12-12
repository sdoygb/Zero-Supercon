"""Check signed Fourier-interpolated phonons against three v4 EPW band paths."""

import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import zipfile

import numpy as np

ROOT = Path(__file__).resolve().parent
RYMEV = 13605.693
CM1 = 109737.316
EPS8 = 1e-8


def inputs(archive, case):
    data = {}
    for filename, digest in case["sha256"].items():
        raw = archive.read("repo/" + digest)
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError("Bad input hash for " + filename)
        data[filename] = raw.decode("ascii")
    return data


def read_dyn(data):
    """Read each star and check its representative against the printed modes."""
    idx = data["dynamical-matrix-0"].splitlines()
    mesh = np.array(idx[0].split(), int)
    qv, mats, expected = [], [], []
    for j in range(1, int(idx[1]) + 1):
        text = data[f"dynamical-matrix-{j}"]
        lines = text.splitlines()
        ntypes, nat = map(int, lines[2].split()[:2])
        cell = np.array([s.split() for s in lines[4:7]], float)
        masses = [float(s.split()[-1]) for s in lines[7 : 7 + ntypes]]
        masses = np.repeat(
            [
                masses[int(s.split()[1]) - 1]
                for s in lines[7 + ntypes : 7 + ntypes + nat]
            ],
            3,
        )
        freqs = [float(s.split()[-2]) for s in lines if "freq (" in s]
        assert len(freqs) == 3 * nat
        expected.append((len(mats), freqs))
        for block in text.split("Diagonalizing")[0].split(
            "Dynamical  Matrix in cartesian axes"
        )[1:]:
            fields = [s.split() for s in block.splitlines() if s.strip()]
            qv.append(fields[0][3:6])
            mat = np.empty((3 * nat, 3 * nat), complex)
            for k in range(1, 4 * nat * nat, 4):
                a, b = np.array(fields[k], int) - 1
                v = np.array(fields[k + 1 : k + 4], float)
                mat[3 * a : 3 * a + 3, 3 * b : 3 * b + 3] = v[:, 0::2] + 1j * v[:, 1::2]
            mats.append(mat)
    qv = np.array(qv, float)
    mats = np.array(mats)
    assert len(qv) == np.prod(mesh)
    assert np.allclose(qv[0], 0)
    np.testing.assert_allclose(mats, mats.swapaxes(1, 2).conj(), atol=1e-12, rtol=0)
    weight = np.sqrt(np.outer(masses, masses))
    raw = np.linalg.eigvalsh(mats / weight)
    evals = np.sign(raw) * np.sqrt(np.abs(raw)) * CM1
    err = max(np.max(np.abs(evals[j] - freq)) for j, freq in expected)
    assert err < 0.005
    # Apply the Gamma on-site sum correction to every q before mass scaling.
    current = mats[0].reshape(nat, 3, nat, 3).sum(axis=2)
    for i in range(nat):
        mats[:, 3 * i : 3 * i + 3, 3 * i : 3 * i + 3] -= current[i]
    # Input q vectors are Cartesian in units of 2pi/alat. The real-space
    # lattice vectors are rows in units of alat. Map onto exact grid points.
    crystal = np.einsum("ij,kj->ik", qv, cell)
    qi = np.rint(crystal * mesh).astype(int)
    assert np.allclose(crystal * mesh, qi, atol=1e-6, rtol=0)
    assert len(np.unique(qi % mesh, axis=0)) == len(qi)
    # Conservative perturbation bound in Ry^2 for eight-place matrix entries.
    rounding = np.sqrt(np.prod(mesh)) * 6 * nat * np.sqrt(2) * 5e-9 / masses.min()
    return cell, mesh, qi / mesh, mats / weight, err, rounding


def wigner(cell, mesh, q, mat):
    """Split each real-space coefficient equally among tied nearest images."""
    origin = np.array(list(product(*(range(n) for n in mesh))))
    shift = np.array(list(product(range(-2, 3), repeat=3)))
    images = origin[:, None, :] + shift[None, :, :] * mesh
    length = np.sum((np.einsum("...i,ij->...j", images, cell)) ** 2, axis=2)
    near = np.abs(length - length.min(axis=1)[:, None]) < 1e-6
    weights = np.broadcast_to(1 / near.sum(axis=1, keepdims=True), near.shape)[near]
    r = images[near]
    assert np.isclose(weights.sum(), np.prod(mesh))
    phase = np.exp(-2j * np.pi * (np.einsum("ij,kj->ik", r, q)))
    fc = (
        (np.einsum("ij,jk->ik", phase, mat.reshape(len(q), -1)))
        * weights[:, None]
        / len(q)
    )
    assert abs(fc.imag).max() < 1e-11
    return r, fc.real


def spectrum(q, r, fc):
    """Eigenvalues in Ry^2 at reciprocal fractional q coordinates."""
    m = int(np.sqrt(fc.shape[1]))
    out = []
    for start in range(0, len(q), 512):
        phase = np.exp(2j * np.pi * np.einsum("ij,kj->ik", q[start : start + 512], r))
        d = np.einsum("ij,jk->ik", phase, fc)
        d = d.reshape(-1, m, m)
        assert np.abs(d - d.conj().swapaxes(1, 2)).max() < 1e-11
        out.append(np.linalg.eigvalsh(d))
    return np.concatenate(out)


def energy(w2, version):
    """Legacy EPW 5.4 uses -eps8 in Ry^2. EPW 5.7 preserves the sign."""
    cutoff = {"5.4": -EPS8, "5.7": 0.0}[version]
    value = np.sqrt(np.abs(w2)) * RYMEV
    return np.where(w2 > cutoff, value, -value)


def audit(name, case, data):
    cell, mesh, q, mat, raw_err, rounding = read_dyn(data)
    r, fc = wigner(cell, mesh, q, mat)
    assert len(r) == case["ws_vectors"]
    test = spectrum(q, r, fc)
    np.testing.assert_allclose(test, np.linalg.eigvalsh(mat), atol=1e-15, rtol=0)

    # phband.freq alternates Cartesian q and a line of frequencies in meV.
    lines = data["phband.freq"].splitlines()[1:]
    path = np.array([s.split() for s in lines[::2]], float)
    pub = np.array([s.split() for s in lines[1::2]], float)
    band = spectrum(np.einsum("ij,kj->ik", path, cell), r, fc)
    version = case["interpolation_version"]
    replay = energy(band, version)
    np.testing.assert_allclose(replay, pub, atol=1e-4, rtol=0)

    dims = case["mesh"]
    indices = np.array(list(product(*(range(n) for n in dims))))
    fine = spectrum(indices / dims, r, fc)
    first = fine[:, 0]
    # Exclude only numerical noise in Gamma translations from nominal counts.
    assert np.max(abs(fine[0, :3])) < 1e-16
    assert np.min(abs(first[1:])) > 1e-16
    signed = energy(fine, "5.7")
    nominal = energy(fine, version)
    floor = case["eps_acustic_cm1"] * RYMEV / CM1
    window = (nominal > floor) & (nominal < 1.0)
    negative = window & (fine < 0)
    positive = window & (fine > 0)
    # Test whether entry rounding can move eigenvalues into or out of the
    # window. A conservative envelope can include additional positive modes.
    lower = (floor / RYMEV) ** 2
    upper = (1 / RYMEV) ** 2
    assert upper < EPS8
    if version == "5.4":
        assert np.all(
            ((-fine > lower + rounding) & (-fine < upper - rounding)) == negative
        )
        assert np.all(
            ((-fine > lower - rounding) & (-fine < upper + rounding)) == negative
        )
    pos_lower = np.sum((fine > lower + rounding) & (fine < upper - rounding))
    pos_upper = np.sum((fine > lower - rounding) & (fine < upper + rounding))
    assert pos_lower <= positive.sum() <= pos_upper

    # Use the first symmetry-equivalent minimum to make results reproducible.
    minimum = np.min(signed[:, 0])
    j = np.flatnonzero(signed[:, 0] <= minimum + 1e-8)[0]
    return dict(
        case=name,
        epw=version,
        raw_max_err_cm1=f"{raw_err:.7f}",
        path_points=len(path),
        path_negative_modes=np.sum(band < -rounding),
        path_replay_max_err_meV=f"{np.max(abs(replay - pub)):.7f}",
        path_sign_preserved_max_err_meV=f"{np.max(abs(energy(band, '5.7') - pub)):.7f}",
        mesh="x".join(map(str, dims)),
        mesh_q=len(first),
        negative_q=np.sum(first[1:] < 0),
        negative_q_lower=np.sum(first[1:] < -rounding),
        min_meV=f"{minimum:.6f}" if minimum < -1e-4 else "0.000000",
        i=indices[j, 0],
        j=indices[j, 1],
        k=indices[j, 2],
        negative_modes_in_window=int(negative.sum()),
        positive_modes_in_window=int(positive.sum()),
        positive_lower=pos_lower,
        positive_upper=pos_upper,
        rounding_Ry2=f"{rounding:.4g}",
    )


def main():
    cases = json.loads((ROOT / "manifest.json").read_text())
    with zipfile.ZipFile(ROOT / "phonons.zip") as z:
        results = [audit(name, case, inputs(z, case)) for name, case in cases.items()]
    with (ROOT / "modes.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for row in results:
        print(row["case"], row["negative_q"], "negative q of", row["mesh_q"])


if __name__ == "__main__":
    main()
