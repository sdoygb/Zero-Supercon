# Reconstructing the signs of soft phonon modes

Two strong-coupling outliers have negative eigenvalues of the interpolated harmonic dynamical matrix, even though their archived phonon band paths contain only nonnegative frequencies. The causes differ.

* **CuTe₂** has negative eigenvalues away from the sampled path. The reconstruction finds none along the 258 path points beyond rounding uncertainty.
* **In** has 54 negative mode samples on the 327-point path itself. At point 123 (one-based), the first branch has signed energy −1.16149 meV. The archived value is +1.1615 meV. The EPW 5.4 sign convention reproduces it.
* **In control** has no such negatives. This is a different crystal geometry, processed with EPW 5.7. It cannot isolate a version effect.

Here a negative energy denotes an imaginary harmonic frequency, represented by −√|ω²| with the energy conversion applied. This tests the archived calculations. Physical stability would require convergence and possibly anharmonicity checks.

## Full nominal meshes

The [spectral support check](SUPPORT.md) tests whether the archived densities could come entirely from broadened real-frequency modes on these meshes.

| Workflow | Grid | q points with any ω² < 0 | Minimum signed meV | Modes with ω² < 0 in window | Modes with ω² > 0 in window |
|---|---|---:|---:|---:|---:|
| CuTe₂ · 46ce | 36 × 36 × 25 | 930 / 32,400 | −3.8011 | 146 | 202 |
| In · 935b | 41 × 41 × 41 | 1,780 / 68,921 | −1.2140 | 1,428 | 2,138 |
| In control · 599f | 33 × 33 × 33 | 0 / 35,937 | 0 | 0 | 116 |

The window is **strictly above 1 cm⁻¹** (0.123984 meV) and below 1 meV after applying the archived version's frequency rule. The two mode columns retain the original eigenvalue sign. Γ translations are excluded from negative counts. One minimum occurs at fractional reciprocal coordinates (11/36, 25/36, 9/25) for CuTe₂ and (1/41, 28/41, 13/41) for In. See [modes.csv](modes.csv) for mesh indices and checks.

**Counts do not measure coupling.** These are all nominal grid points before electronic selection. The retrieved files lack the selected q list and mode-resolved matrix elements required to infer the share of λ or a shift in Tc. A useful follow-up is to recompute the same electronic selection and α²F twice, changing only how negative eigenvalues enter the frequency threshold, and check the affected q regions with denser DFPT.

## Reproduction

Run from this directory with Python and NumPy, without optimization flags.

```sh
python reconstruct.py
python support.py
python test_reconstruct.py
```

The replay checks all SHA-256 hashes, reconstructs the grids and writes [modes.csv](modes.csv). Tests also check the exact threshold boundary and the analytic dispersion of a monoatomic chain. To rebuild the input subset from a local v4 archive, run `python extract_modes.py /path/to/EPW-screening.aiida --out rebuilt`. This needs about 1.1 GiB of temporary storage for SQLite. Compare the rebuilt manifest and member hashes. No network access or live AiiDA service is required.

[manifest.json](manifest.json) traces each superconductivity workflow to the interpolation job that supplied its final calculation. The extractor follows relocated stashes to link each band calculation to the same original EPW data. The two 5.4 interpolations explicitly set `use_ws = false`. The control uses the [5.7 default](https://github.com/QEF/q-e/blob/qe-7.2/EPW/src/epw_readin.f90#L647). Generation and path logs confirm zone-centred Wigner–Seitz cells.

## Method and checks

1. Read every star from the DFPT matrices. The representative frequencies before correction agree with the printed values to within 0.000047 cm⁻¹. Apply the [Γ on-site sum correction at every q](https://github.com/QEF/q-e/blob/qe-7.2/EPW/src/dynmat_asr.f90#L393-L412) before mass scaling.
2. Convert [Cartesian path coordinates](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/printing.f90#L1075-L1102) in 2π/alat to reciprocal fractions by dotting with the direct lattice vectors in alat units. Transform the coarse matrices to real space, sharing each coefficient equally among [tied nearest periodic images](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/wigner.f90#L303-L330). The image counts match the three band logs (57, 133 and 243). Interpolating back to the coarse grid recovers all corrected eigenvalues within 10⁻¹⁵ Ry².
3. Diagonalize at the path and mesh points. The [5.4 fine loop](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/ephwann_shuffle.f90#L1249-L1266) assigns a positive magnitude when ω² > −10⁻⁸ Ry², including imaginary modes below about 1.36057 meV in magnitude. See the [unit conversions and eps8](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/constants_epw.f90#L47-L71). The [5.7 loop](https://github.com/QEF/q-e/blob/qe-7.2/EPW/src/ephwann_shuffle.f90#L1311-L1321) preserves the sign. The 5.4 [frequency writer](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/io_eliashberg.f90#L1288-L1301) uses these values before the [spectral cutoff](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/supercond.f90#L322-L338). Release sources describe the expected behavior. The exact executable builds are unavailable.
4. The version-specific rules reproduce all 4,299 archived path samples within 0.000067 meV. Preserving the sign instead raises the maximum discrepancy to 2.323 meV for In. Agreement on a path does not validate every off-path frequency.

**Rounding check.** At fixed cells, masses, q points and image choices, allow each real and imaginary matrix component to move half a final decimal (5 × 10⁻⁹). For n atoms the row-sum bound after the on-site correction and mass scaling is 6n√2 × 5 × 10⁻⁹ / mₘᵢₙ. For N coarse points the Fourier interpolation amplifies that bound by at most √N, by Parseval and Cauchy–Schwarz with image weights summing to one per coefficient. Hermitian eigenvalues shift by at most this bound. At least 928 CuTe₂ and 1,780 In mesh points retain negative eigenvalues. Both counts of negative modes in the window are unchanged. The positive-mode intervals are 202–204, 2,138–2,154 and 116–116. This bounds only the effect of matrix print precision.

## Data credit

[Materials Cloud v4](https://doi.org/10.24435/materialscloud:x2-ap), M. Bercx et al., *Charting the landscape of Bardeen-Cooper-Schrieffer superconductors in experimentally known compounds* (2025), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [phonons.zip](phonons.zip) repacks 63 unmodified members from `EPW-screening.aiida` under their original content hashes. The manifest and numerical diagnostics are derived here. See also the [research paper](https://doi.org/10.1103/sb28-fjc9).
