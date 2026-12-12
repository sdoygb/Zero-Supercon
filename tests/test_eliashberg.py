"""Numerical and input checks for the optional full-spectrum path."""

import json
from pathlib import Path

import numpy as np
import pytest

from zero_supercon import EliashbergScan, eliashberg_scan
from zero_supercon.chain import MEV_TO_K
from zero_supercon.eliashberg import _crossing

X = np.array([0.75, 2.5, 7.0, 12.0, 24.5])
Y = np.array([0.01, 0.18, 0.72, 0.51, 0.0])


def test_unfolded_gap_equation():
    # Build the signed, nonsymmetric equation directly, with a cutoff that
    # includes some but not all Matsubara frequencies. Use interval-wise
    # integration independently of the folded kernel's quadrature weights.
    t = np.array([10.0, 15.0, 20.0])
    n, cutoff, mu = 16, 60.0, 0.13
    result = eliashberg_scan(X, Y, t, mu_star=mu, n_matsubara=n, mu_cutoff=cutoff)
    assert isinstance(result, EliashbergScan)
    for temp, leading in zip(t, result.eigenvalues):
        kt = temp / MEV_TO_K
        wn = np.pi * kt * (2 * np.arange(-n, n) + 1)
        diff = wn[:, None] - wn
        density = 2 * X * Y / (X**2 + diff[:, :, None] ** 2)
        q = ((density[:, :, 1:] + density[:, :, :-1]) * np.diff(X) / 2).sum(axis=2)
        z = 1 + (np.pi * kt / wn) * (q * np.sign(wn)).sum(axis=1)
        mask = np.abs(wn) < cutoff
        pairing = q - mu * np.outer(mask, mask)
        a = np.pi * kt * pairing / (z[:, None] * np.abs(wn))
        # Restrict the unfolded operator to even gaps under n -> -n-1.
        even = a[n:, n:] + a[n:, :n][:, ::-1]
        assert leading == pytest.approx(np.linalg.eigvals(even).real.max(), abs=1e-12)


def test_units_scaling_and_no_crossing():
    grid = np.arange(5.0, 51.0)
    kwargs = dict(mu_star=0.1, n_matsubara=100)
    r = eliashberg_scan(X, Y, grid, **kwargs)
    assert r.Tc_K is not None
    in_kelvin = eliashberg_scan(X * MEV_TO_K, Y, grid, unit_to_K=1, **kwargs)
    np.testing.assert_allclose(r.eigenvalues, in_kelvin.eigenvalues, atol=1e-12)
    scaled = eliashberg_scan(2 * X, Y, 2 * grid, **kwargs)
    assert scaled.Tc_K == pytest.approx(2 * r.Tc_K)
    above = eliashberg_scan(X, Y, [60, 70], **kwargs)
    assert above.Tc_K is None
    assert np.all(above.eigenvalues < 1)


def test_crossing_requires_a_single_resolved_transition():
    t = np.array([2.0, 3.0, 5.0, 8.0])
    assert _crossing(t, np.array([1.5, 1.2, 0.8, 0.7])) == pytest.approx(4.0)
    assert _crossing(t, np.array([1.5, 1.0, 0.8, 0.7])) == 3.0
    for values in (
        [1.0, 0.9, 0.8, 0.7],
        [1.4, 1.0, 1.0, 0.6],
        [1.4, 0.8, 1.2, 0.8],
        [1.3, 1.2, 1.1, 1.0],
    ):
        assert _crossing(t, np.array(values)) is None


def test_uncovered_coulomb_window():
    with pytest.raises(ValueError, match="Increase n_matsubara"):
        eliashberg_scan(X, Y, [1, 2], mu_star=0.1, n_matsubara=10)
    # With no repulsion the Coulomb mask is irrelevant.
    r = eliashberg_scan(X, Y, [1, 2], mu_star=0, n_matsubara=10)
    assert np.isfinite(r.eigenvalues).all()


def test_numpy_integer_grid_count():
    grid = [15, 20]
    ref = eliashberg_scan(X, Y, grid, mu_star=0.1)
    scan = eliashberg_scan(X, Y, grid, mu_star=0.1, n_matsubara=np.uint8(150))
    np.testing.assert_allclose(ref.eigenvalues, scan.eigenvalues)


@pytest.mark.parametrize(
    "arg, bad",
    [
        ("omega", [1, 2, 3]),
        ("omega", [0, 2, 3, 4, 5]),
        ("omega", [1, 2, 3, 3, 5]),
        ("omega", [1, 2, 3, 4, np.inf]),
        ("a2f", [0, 0.1, -0.1, 0.5, 0]),
        ("a2f", [0, 0, 0, 0, 0]),
        ("a2f", Y + 1j),
        ("mu_star", np.array([0.13])),
        ("a2f", [0, 1, np.nan, 1, 0]),
        ("temperatures_K", [30, 10]),
        ("temperatures_K", [10]),
        ("temperatures_K", [0, 10]),
        ("mu_star", -0.1),
        ("mu_star", np.nan),
        ("mu_cutoff", 0),
        ("unit_to_K", np.inf),
        ("n_matsubara", 1.5),
        ("n_matsubara", 0),
    ],
)
def test_invalid_input(arg, bad):
    args = dict(omega=X, a2f=Y, temperatures_K=[15.0, 20.0], mu_star=0.1)
    args[arg] = bad
    with pytest.raises(ValueError):
        eliashberg_scan(**args)


def test_strong_coupling_jarvis():
    path = Path(__file__).resolve().parents[1] / "data" / "jarvis_supercon.json"
    if not path.is_file():
        pytest.skip("JARVIS spectra unavailable")
    record = next(r for r in json.loads(path.read_text()) if r["jid"] == "JVASP-19694")
    x, y = record["a2F_original_x"], record["a2F_original_y"]
    r = eliashberg_scan(x, y, [24.0, 25.0], mu_star=0.1, n_matsubara=50)
    # Reference from direct diagonalization on 100 signed frequencies.
    assert r.eigenvalues[-1] == pytest.approx(0.9882139494654731, abs=1e-11)
    fine = np.arange(24.0, 25.01, 0.05)
    a = eliashberg_scan(x, y, fine, mu_star=0.1)
    b = eliashberg_scan(x, y, fine, mu_star=0.1, n_matsubara=300)
    assert a.Tc_K == pytest.approx(24.383, abs=0.001)
    assert abs(a.Tc_K - b.Tc_K) < 0.002
