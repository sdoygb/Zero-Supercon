"""Optional full-spectrum, isotropic, even-frequency linearized Eliashberg scan."""

from dataclasses import dataclass
from typing import Optional

import numpy as np

from .chain import MEV_TO_K


@dataclass
class EliashbergScan:
    """Leading eigenvalues on the requested grid and an optional crossing in K."""

    temperatures_K: np.ndarray
    eigenvalues: np.ndarray
    Tc_K: Optional[float]


def _crossing(t, eigen):
    # Require samples strictly above and below, with at most one exact hit.
    above = eigen > 1
    below = eigen < 1
    left = int(above.sum()) - 1
    right = len(t) - int(below.sum())
    if (
        left < 0
        or right == len(t)
        or right - left > 2
        or not above[: left + 1].all()
        or not below[right:].all()
    ):
        return None
    if right == left + 2:
        return float(t[left + 1])
    fraction = (eigen[left] - 1) / (eigen[left] - eigen[right])
    return float(t[left] + fraction * (t[right] - t[left]))


def eliashberg_scan(
    omega,
    a2f,
    temperatures_K,
    *,
    mu_star,
    n_matsubara=150,
    mu_cutoff=None,
    unit_to_K=MEV_TO_K,
):
    """Scan the linearized pairing kernel at specified temperatures in kelvin.

    Supply a strictly increasing positive energy grid (default meV), a matching
    nonnegative alpha^2 F density and a strictly increasing positive temperature
    grid. Use the same energy unit for omega and mu_cutoff. The latter defaults
    to ten times the final energy, following Zd022. Set mu_star explicitly at
    this cutoff. The Coulomb mask acts on both frequencies.

    Keep n_matsubara positive frequencies and all their negative partners.
    Increase this count and refine the temperature grid to check convergence.
    The returned Tc_K is a linear interpolation at a single observed downward
    crossing of +1, or None when no such bracket is resolved. The eigenvalues
    are always available for inspection. No extrapolation is performed.
    """
    if any(np.iscomplexobj(a) for a in (omega, a2f, temperatures_K)):
        raise ValueError("Energies, densities and temperatures must be real")
    x = np.asarray(omega, dtype=float)
    y = np.asarray(a2f, dtype=float)
    t = np.array(temperatures_K, dtype=float, copy=True)
    if (
        x.ndim != 1
        or len(x) < 3
        or x.shape != y.shape
        or not np.isfinite(x).all()
        or x[0] <= 0
        or np.any(np.diff(x) <= 0)
    ):
        raise ValueError(
            "Supply matching arrays with at least three increasing positive energies"
        )
    if not np.isfinite(y).all() or np.any(y < 0) or not np.any(y > 0):
        raise ValueError("a2f must be finite, nonnegative and nonzero")
    if (
        t.ndim != 1
        or len(t) < 2
        or not np.isfinite(t).all()
        or t[0] <= 0
        or np.any(np.diff(t) <= 0)
    ):
        raise ValueError("Supply at least two increasing positive temperatures in K")
    for value in (mu_star, unit_to_K, mu_cutoff):
        if value is not None and (np.ndim(value) != 0 or np.iscomplexobj(value)):
            raise ValueError("mu_star, unit_to_K and mu_cutoff must be real scalars")
    if mu_star is None or not np.isfinite(mu_star) or mu_star < 0:
        raise ValueError("mu_star must be finite and nonnegative")
    if unit_to_K is None or not np.isfinite(unit_to_K) or unit_to_K <= 0:
        raise ValueError("unit_to_K must be finite and positive")
    if mu_cutoff is None:
        mu_cutoff = 10 * x[-1]
    if not np.isfinite(mu_cutoff) or mu_cutoff <= 0:
        raise ValueError("mu_cutoff must be finite and positive")
    n = n_matsubara
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 1:
        raise ValueError("n_matsubara must be a positive integer")
    n = int(n)
    if mu_star and (2 * n + 1) * np.pi * t[0] < mu_cutoff * unit_to_K:
        raise ValueError(
            "Coulomb cutoff extends beyond the grid at the lowest temperature. "
            "Increase n_matsubara or raise the lower temperature bound."
        )

    # Trapezoid weights for 2 alpha^2 F / omega on a possibly nonuniform grid.
    dx = np.diff(x)
    w = y / x * (np.r_[dx, 0.0] + np.r_[0.0, dx])
    i = np.arange(n)
    same = np.abs(i[:, None] - i)
    opposite = i[:, None] + i + 1
    odd = 2 * i + 1
    transfer = 2 * np.pi * np.arange(2 * n) / unit_to_K
    eigen = np.empty_like(t)
    for k, temp in enumerate(t):
        ratio = (transfer * temp)[:, None] / x
        q = np.einsum("ij,j->i", 1 / (1 + ratio**2), w)
        # Fold the two signs of each Matsubara pair. d_i = (2i+1) Z_i.
        a, b = q[same], q[opposite]
        d = odd + (a - b).sum(axis=1)
        mask = np.pi * temp * odd < mu_cutoff * unit_to_K
        pairing = a + b - 2 * mu_star * np.outer(mask, mask)
        symmetric = pairing / np.sqrt(np.outer(d, d))
        eigen[k] = np.linalg.eigvalsh(symmetric)[-1]
    if not np.isfinite(eigen).all():
        raise ValueError("Nonfinite eigenvalue")
    return EliashbergScan(t, eigen, _crossing(t, eigen))
