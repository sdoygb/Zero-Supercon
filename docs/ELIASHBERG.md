# Full-spectrum temperature scans

Use [the example in the README](../README.md#可选的全谱计算) to compare spectral shapes or check a strong-coupling estimate. This optional calculation uses only NumPy. It implements the linearized, isotropic, even-frequency model in Zd022 §1. The original chain still returns its moment-based estimates. A scalar coupling and log mean do not determine the spectral function.

## Conventions

* Enter α²F on a positive increasing grid (default meV). A nonuniform mesh is fine. The integrator uses the trapezoid rule over the supplied interval. Zeros or negative energies, negative densities and nonfinite data are rejected. An energy of zero would require a separate prescription for the limiting integrand.
* Choose μ* for the Coulomb window in use. The default window extends to ten times the last energy. Set `mu_cutoff` in the same units as the spectrum to hold it fixed when changing the grid endpoint. μ* is cutoff-dependent. Using the same numerical value in a moment formula is a comparison convention.
* The scan returns the largest algebraic eigenvalue at each requested temperature. `Tc_K` is interpolated only with samples strictly above and below +1 around a single downward crossing. An isolated exact hit between them is accepted. Refine the temperature grid near the transition. A finite, hard Coulomb cutoff can produce small jumps as a frequency enters or leaves the window.
* Double `n_matsubara` to check convergence. For nonzero μ*, the solver checks that the first omitted frequency at the **lowest** requested temperature is outside the window. This is a necessary coverage check. Contributions to the phonon sums can extend further. Dense diagonalization uses quadratic memory and cubic time per temperature.

## Folded equation

With N positive frequencies and N negative partners, write $w_b$ for the trapezoid weights of $2\alpha^2F(E)/E$ and $m_i$ for the indicator that $(2i+1)\pi k_BT$ is below the Coulomb cutoff. For $0 \leq i,j < N$, set

$$
q_l=\sum_b w_b\frac{E_b^2}{E_b^2+(2\pi l k_BT)^2},\quad
d_i=2i+1+\sum_j(q_{|i-j|}-q_{i+j+1}).
$$

The sign-weighted normal sum gives $d_i=(2i+1)Z_i$. The even gap adds both signs. Rescaling the resulting matrix by diagonal similarity gives

$$
K_{ij}=\frac{q_{|i-j|}+q_{i+j+1}-2\mu^*m_i m_j}{\sqrt{d_i d_j}}.
$$

[Tests](../tests/test_eliashberg.py) compare this reduction with an independently integrated, nonsymmetric signed-frequency equation. The [research script](../papers/src/eliashberg_full.py) uses indices −N through +N. The paired grid uses −N through N−1 to keep both signs matched. The scan supports interpolation on an explicit grid, while the research script uses bisection.

## Reproduce the grid check

From a checkout containing the JARVIS data, run

~~~sh
python examples/eliashberg_convergence.py --out convergence.csv
~~~

Use `--jobs 4` for parallel runs with sufficient memory. The example selects the same 184 rows as [the published comparison script](../papers/src/eliashberg_clean.py). It reproduces that script’s bin selection for comparison, recording the dropped count in each row. Fifteen rows have dropped bins. It starts from each rounded model temperature and scans 0.8 to 1.25 times that value. Six successive five-point scans refine the bracket. N is at least 150 and large enough to cover the Coulomb window at the low end. The final column doubles N.

At the archived temperature, `window_ratio` compares the Coulomb cutoff with the first omitted negative frequency at N = 150. Ratios above one indicate incomplete coverage. The median absolute relative changes are

| Window at reference | Rows | From archived value to 2N | From N to 2N |
| --- | ---: | ---: | ---: |
| Exceeds first omitted frequency | 126 | 5.700% | 0.152% |
| Covered | 58 | 0.053% | 0.052% |

For example, JVASP-103018 moves from 1.404 K in the stored table to 1.545 K at N = 579 and 1.543 K at twice that count. The stronger-coupling example JVASP-19694 changes from 24.383 K to 24.382 K at 2N = 300.

These are changes in model outputs under numerical refinement. The starting grid, frequency pairing, temperature search and constants differ from the stored calculation. Comparing the last two columns isolates the effect of doubling the Matsubara count within the new method. The exercise uses the original estimates to choose search windows and does not measure performance on experimental data.
