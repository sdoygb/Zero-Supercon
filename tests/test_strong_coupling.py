"""Independent checks for the optional strong-coupling benchmark."""

import csv
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench.strong_coupling import compare, extract
from zero_supercon.chain import MEV_TO_K


def test_signed_matsubara_matrix():
    # Unfold both signs and build the original nonsymmetric gap equation,
    # independently of the positive-frequency reduction and symmetrization.
    x = np.array([1.2, 7.0, 28.0])
    w = np.array([0.35, 1.2, 0.65])
    t, mu, cutoff = 15.0, 0.13, 73.0
    kt = t / MEV_TO_K
    wn = np.pi * kt * np.arange(-99, 100, 2)
    wn = wn[np.abs(wn) < cutoff]
    diff = wn[:, None] - wn
    q = sum(v * e**2 / (diff**2 + e**2) for e, v in zip(x, w))
    z = 1 + (np.pi * kt / wn) * (q @ np.sign(wn))
    matrix = (np.pi * kt) * (q - mu) / (z[:, None] * np.abs(wn))
    ref = np.linalg.eigvals(matrix).real.max()
    assert compare.leading(x, w, t, mu, cutoff) == pytest.approx(ref, abs=1e-12)
    assert compare.leading(2 * x, w, 2 * t, mu, 2 * cutoff) == pytest.approx(ref, abs=1e-12)


def test_debye_control_and_crossing():
    x, w = compare.debye(2.0, 150.0)
    np.testing.assert_allclose(compare.moments(x, w)[:2], [2.0, 150.0])
    grid = np.array([2.0, 3.0, 4.0])
    assert compare.crossing(grid, np.array([2.0, 1.2, 0.8])) == pytest.approx(3.5)
    for values in [[0.9, 0.7, 0.5], [2.0, 1.8, 1.6], [1.2, 0.9, 1.1], [2.0, np.nan, 0.2]]:
        with pytest.raises(ValueError):
            compare.crossing(grid, np.array(values))


def test_trace_audit():
    subunit = np.array([[1.0, 0.8], [2.0, 0.7]])
    assert extract.trace_audit(subunit, 40.0)["trace"] == "subunit"
    local = np.array([[1.0, 1.2], [2.0, 0.8], [3.0, -0.7]])
    assert extract.trace_audit(local, 1.5)["trace"] == "bracket"
    # The neighbour of +1 in eigenvalue order need not be the next temperature.
    jump = np.array([[1.0, 1.5], [2.0, -1.3], [5.0, -0.5]])
    info = extract.trace_audit(jump, 2.0)
    assert (info["trace"], info["T_above_K"], info["T_below_K"]) == ("check", 1.0, 5.0)


def test_panel():
    with (compare.HERE / "screen.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 250
    assert sum(r["trace"] == "subunit" for r in rows) == 21
    panel = {r["workflow"]: r for r in rows if float(r["lambda_first"]) > 1.5}
    assert len(panel) == 28
    assert sum(float(r["lambda_min"]) > 1.5 for r in rows) == 27
    with (compare.HERE / "comparison.csv").open() as f:
        results = {r["workflow"]: r for r in csv.DictReader(f)}
    with np.load(compare.HERE / "spectra.npz", allow_pickle=False) as data:
        assert set(panel) == set(results) == set(data.files)
        for key, row in panel.items():
            table = data[key]
            assert table.shape == (500, 11)
            assert np.all(np.diff(table[:, 0]) > 0) and np.all(table[:, 1:] >= 0)
            # Integrate by grid spacing instead of dividing by the bin index.
            lam = (2 * table[:, 1:] / table[:, :1]).sum(axis=0) * table[-1, 0] / 500
            np.testing.assert_allclose(
                [lam[0], lam.min(), lam.max()],
                [float(row[k]) for k in ("lambda_first", "lambda_min", "lambda_max")],
                atol=3e-6,
                rtol=0,
            )
        key = next(k for k in panel if panel[k]["cell"] == "CuTe2")
        spec = data[key]
        w = 2 * spec[:, 1] / np.arange(1, 501)
        tc = compare.scan(spec[:, 0], w)
        assert tc == pytest.approx(float(results[key]["ME_K"]), abs=1e-5)
