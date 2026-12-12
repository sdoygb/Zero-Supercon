# Can broadening of real modes alone explain the low-energy data?

For the two outliers in the [sampling comparison](../SAMPLING.md), the answer is **no under the reconstructed grid and the archived Gaussian model**. An imaginary mode displayed as positive need not contribute to the spectrum. We can test whether the spectrum itself needs weight below the first eligible real mode, without knowing the electronic selection.

| Workflow | First eligible real mode (meV) | Tested floor (meV) | Lower estimate of test statistic | Reflected modes between cutoff and floor |
|---|---:|---:|---:|---:|
| CuTe₂ · 46ce | 0.196968 | 0.190 | +1.237 × 10⁻⁵ | 8 |
| In · 935b | 0.180406 | 0.170 | +7.310 × 10⁻⁵ | 56 |

The null model requires a value **≤ 0**. Counts refer to the full nominal mesh, including symmetry copies. Run `python support.py` here with NumPy to reproduce [support.csv](support.csv) from the [reconstruction inputs](README.md), the [first-width spectra](../spectra.npz) and [widths](../meshes.csv). The synthetic tests include a center exactly at the proposed floor.

## A test that allows arbitrary electronic weights

Let $y_i$ be the density at bin $i$ on the [positive grid](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/io_eliashberg.f90#L603-L622), with $d=E_{500}/500$. Suppose

$$
y_i=\sum_k c_k \exp[-(id-\Omega_k)^2/s^2],\qquad c_k\ge 0,\quad \Omega_k\ge a.
$$

Use the first [Gaussian width](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/supercond.f90#L314-L338) $s$ from each interpolation input (0.223293557 and 0.142461534 meV). The positive coefficients incorporate the [electronic factors](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/io_eliashberg.f90#L783-L790), [squared coupling](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/io_eliashberg.f90#L1406-L1426) and normalization. Any subset of eligible modes is allowed.

Use bins 1, 3, …, 23. Completing the square gives

$$
u_j=y_{1+2j}\exp[((1+2j)^2-1)d^2/s^2]
=\sum_k c_k\exp[-(d-\Omega_k)^2/s^2] z_k^j,\qquad
z_k=\exp(4d\Omega_k/s^2).
$$

For any real polynomial $B$ of degree at most five, form $P(z)=(A-z)B(z)^2$ with $A=\exp(4da/s^2)$. Every allowed $z_k$ is at least $A$, hence $P(z_k)\le0$. If $p_j$ are the ascending coefficients of $P$, it follows that $\sum_j p_j u_j\le0$. A positive value rules out the proposed support, even allowing a continuum of centers above the floor. This is an algebraic consistency check, without a statistical significance interpretation.

The coefficients in [support.py](support.py) were chosen after inspecting the data. We searched for positive directions of the matrix $A u_{i+j}-u_{i+j+1}$ after rescaling by $\sqrt{u_{2i}u_{2j}}$. Verification uses the fixed coefficients directly. Divide by the sum of absolute coefficients on the original density samples so the result has density units. The lower estimate allows ±5.1 × 10⁻⁸ independently in density, last energy and width. Bound each transformed reading by monotonicity, then minimize over both endpoints of the interval for $A$ since the coefficients are affine in $A$. The [exponential floor](https://github.com/QEF/q-e/blob/qe-6.8/Modules/w0gauss.f90#L61-L69) at exp(−200) is negligible at this precision. For spectral area at most the direct λ times the last energy divided by two, its per-bin effect is below 10⁻⁸³.

## Is the interval empty of eligible real modes?

Use the [reconstructed matrices](README.md) with the archived 1 cm⁻¹ cutoff. To test printed matrix precision near the cutoff, let $K$ be the row of interpolation coefficients at a fine q point, $m_i$ the masses repeated for each Cartesian direction, $n$ the number of atoms and $\epsilon=\sqrt{2}\,5\times10^{-9}$. In Ry² the Hermitian eigenvalue perturbation is bounded by

$$
\epsilon\left(\|K\|_1\sum_i 1/m_i + 3n/\min_i m_i\right).
$$

The first term bounds the Frobenius norm of the mass-scaled perturbation. The second bounds the row sums of the on-site Γ correction, constant across the grid because the interpolation coefficients sum to one. We evaluate the row explicitly near the interval and otherwise use the square root of the number of coarse points. The smallest distance of a squared frequency from the interval between squared cutoff and squared floor exceeds the bound by factors of 1.32 and 1.75 respectively.

These numerical checks assume the printed cell, masses, grid and image choices. We use every printed star member, whereas [EPW can generate members by symmetry](https://github.com/QEF/q-e/blob/qe-7.2/EPW/src/dynmat_asr.f90#L365-L430). The executable and selected q list are unavailable. The 5.4 sign convention supplies possible centers in both gaps. Attributing a particular coupling or a Tc error to those modes requires a controlled rerun with and without sign preservation.
