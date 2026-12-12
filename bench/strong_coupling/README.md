# A strong-coupling comparison on 28 computed spectra

[Issue #1](https://github.com/sdoygb/Zero-Supercon/issues/1) asks how well a moment formula represents strong-coupling spectra from dynamically screened structures. This benchmark adds 28 workflows covering 24 reduced compositions, selected from 250 calculations by [Bercx et al. (2025)](https://doi.org/10.1103/sb28-fjc9). All temperatures here are **model outputs**. The parent study discusses false positives and magnetic competitors. The sample has no room-temperature examples.

**Sampling and stability matter.** In 6 of 23 pairs below a 0.5 K mesh-change threshold in the archived estimate, the full-spectrum result changes by at least 0.5 K. The two largest spectral-shape outliers, In and CuTe₂, have imaginary harmonic modes in a reconstruction of their fine grids. See [sampling and phonon checks](SAMPLING.md) before using these cases as stable references.

## Main result

At the same numerical Coulomb parameter of 0.13, the median ratio of the linearized isotropic result (ME) to full Allen–Dynes (AD) is **1.139**. A change of Coulomb convention brings the median to **1.042** and reverses the ordering for 9 of 28 rows. A universal correction factor would miss both that sensitivity and the effect of spectral shape.

| Ratio at the first broadening | 25th percentile | Median | 75th percentile |
| --- | ---: | ---: | ---: |
| ME / McMillan, same numerical μ* | 1.306 | 1.351 | 1.666 |
| ME / full AD, same numerical μ* | 1.086 | 1.139 | 1.244 |
| ME / full AD, illustrative 10:1 cutoff conversion | 0.988 | 1.042 | 1.132 |
| ME / ME on matched Debye spectrum | 0.962 | 1.004 | 1.128 |

The last row isolates the effect of replacing the spectrum with a Debye shape at the same coupling and log mean, following the comparison in Zd022. The median is close to one but the largest two ratios are about 2.00. These two spectra (In and CuTe₂) place about 47% and 38% of their coupling below 1 meV. Treat them as tests of sensitivity to low-energy weight. For example, changing to trapezoidal quadrature moves the CuTe₂ ME/AD ratio from 2.291 to 2.120. No individual low-energy feature is established experimentally here.

The quartiles weight each workflow once. Four TaS₂ and two TaSe₂ entries recur across sources or cells. Taking the median ratio within each reduced composition first moves the same-μ* ME/AD median from 1.139 to 1.171.

## Reproduce offline

From the repository root, with NumPy installed, run

```sh
python bench/strong_coupling/compare.py --out comparison.csv
python -m pytest -q tests/test_strong_coupling.py
```

The first command reads [screen.csv](screen.csv) and [spectra.npz](spectra.npz). Use `--jobs 4` for parallel scans, preferably with one BLAS thread per worker. [comparison.csv](comparison.csv) contains the reference results. Join on the workflow UUID because the cell formula can recur.

* **Screen.** The source group `paper/workchains/scon` has 250 workflows with final spectral and temperature outputs. The first stored broadening has λ > 1.5 in 28 cases (λ = 1.503–5.093). Of these, 27 stay above the threshold at all ten widths. C₂Cl₂Y₂ crosses the threshold under both a width change and a change of quadrature.
* **Spectra.** Each UUID in the NPZ identifies a numeric 500 × 11 matrix. The columns are energy in meV followed by ten α²F densities in archive order. The first width is in `width_meV`. Each further width increases by 0.05 meV. These are alternative numerical broadenings of the same calculation. Use the same weights for the gap equation and both moment estimates.
* **Integration.** For one-based bin i, the uniform positive grid has Eᵢ = i ΔE. Use wᵢ = 2 α²Fᵢ / i. Summing to each bin reproduces all ten cumulative coupling columns to within 10⁻⁶ for all 250 records. The `trap` columns instead give half weight to the two sampled endpoints. The usual package integration is unchanged.
* **Moments.** Sum w for λ. Weight log energy and squared energy by w/λ, then exponentiate and take the square root respectively and convert to kelvin. Call the package's `allen_dynes` with and without the RMS frequency for AD and McMillan. The Debye control uses 500 midpoint weights proportional to energy and rescales their frequencies to match the discrete log mean exactly.

## Independent linearized calculation

For positive Matsubara indices i,j, use energies in meV and the folded, even-frequency kernel

$$
q_k = \sum_b w_b \frac{E_b^2}{E_b^2+(2\pi k k_B T)^2},\qquad
D_i = 2i+1+\sum_j (q_{|i-j|}-q_{i+j+1}),
$$

$$
K_{ij} = \frac{q_{|i-j|}+q_{i+j+1}-2\mu^*}{\sqrt{D_iD_j}}.
$$

The tests compare this symmetric form with the signed, unfolded gap equation. Both normal and pairing sums retain fermionic frequencies up to 500 meV. The code tracks the **largest algebraic eigenvalue** and requires a single downward crossing of +1 on a 2–64 K scan. Temperatures between adjacent grid points are linearly interpolated. It does not read the archived Tc as input to the solve.

* The default spacing is 1 K. Halving the spacing changes the first-width results by at most 0.017 K. The finite frequency count changes in steps with temperature. The printed digits support regression checks, not physical precision.
* Doubling the energy cutoff at fixed μ* shifts temperatures by up to 0.55 K. This changes the effective Coulomb scale. Varying μ* between 0.10 and 0.16 at the original cutoff spans a median of 1.97 K. The largest ME span over ten numerical broadenings is 0.116 K.
* [Lee et al., following Eq. 28](https://doi.org/10.1038/s41524-023-01107-3) discuss the cutoff dependence of the Coulomb parameter. The `scaled` control keeps μ*₍ME₎ = 0.13 and uses μ*₍AD₎ = 0.13 / (1 + 0.13 ln 10) ≈ 0.10005. The 10:1 ratio is illustrative. The actual 500 meV cutoff divided by the last spectral bin ranges from about 2.45 to 35.6.
* The 240 available final parameter nodes specify μ* = 0.13, a 0.5 eV cutoff and the first stored broadening. Ten rows lack that node, including Ge₂Nb₆ in this panel. The benchmark applies the same settings to all rows. It does not reconstruct every EPW solver or convergence setting.

## Auditing the archive labels

[extract.py](extract.py) records the archived values separately. Its inverse interpolation check sorts the stored trace by eigenvalue and records the two samples around +1. In the CSV, `above` and `below` refer to the eigenvalue, not temperature. The three flags describe the archive only.

| Trace flag | All 250 | Panel | Meaning |
| --- | ---: | ---: | --- |
| bracket | 215 | 14 | Adjacent positive samples span +1 in temperature order. |
| check | 14 | 14 | Sorting by eigenvalue pairs nonadjacent temperatures across a change of sign. |
| subunit | 21 | 0 | Every sampled absolute eigenvalue is below one. |

The 229 inverse interpolations match the archive to 10⁻⁸ K. For example, the stored Nb₆Sn₂ result of 25.613 K can be reconstructed from 24 K (+1.1988641) and 40 K (−0.7737763). This does not establish a positive-mode crossing there. Among the 21 subunit traces, 18 store 40 K and three store zero. The 18 have linked calculation source code returning 40 K when inverse interpolation raises a value error. The three zero entries lack that provenance. [A related workflow change](https://github.com/aiidaplugins/aiida-epw/pull/74) addresses unresolved crossings.

In the panel the median absolute difference between our ME result and the archived value is 0.0095 K for the 14 local brackets and 0.274 K for the 14 flagged traces. Different numerical settings and interpolation rules can contribute. The flags alone do not identify a material's true transition or establish which values were used in the published analysis.

## Replaying the EPW solver on 240 scans

Why does a positive eigenvalue sometimes jump to a negative value? [replay.py](replay.py) compares two solvers on the **same matrix at the same temperature**. It keeps only the 240 workflows with linked settings. This leaves 27 of the 28 strong-coupling cases and 213 lower-coupling controls. The calculation runs offline with NumPy. From the repository root run

```sh
python bench/strong_coupling/replay.py --jobs 4 --out replay.csv --points points.csv
```

Use one BLAS thread per process if needed. `--points` is optional. [replay.npz](replay.npz) holds the stored signed eigenvalues keyed by UUID on consecutive 1 K steps starting at 1 K. Some traces end early. The keys ending in `_control` contain energy and first-width density for the controls. The other spectra come from `spectra.npz`. The extractor verifies the settings against the linked input parameters.

The power iteration reproduced **all 9,141 archived readings** to within 6 × 10⁻⁸. Direct diagonalization found 14 negative readings across seven workflows where the largest eigenvalue was still above +1. For example, at 25 K in Nb₆Sn₂ the power estimate is −1.243007 and the largest eigenvalue is +1.139779. The direct branch crosses between 27 and 28 K. Its linear interpolation gives 27.576 K versus 25.613 K in the archive.

| Archived trace | With settings | Direct downward crossing | Median absolute change in K where both exist |
| --- | ---: | ---: | ---: |
| Local bracket | 209 | 208 | 0.057 |
| Nonlocal pair | 13 | 13 | 0.253 |
| Below threshold | 18 | 0 | — |

The one lost local crossing is B₄C₄Ca₂ (`2a626665…`), with power estimate 1.0052912 and largest eigenvalue 0.9993131 at the 1 K lower limit. Blank temperatures in [replay.csv](replay.csv) mean no resolved crossing in the sampled range. The 27 direct crossings in the strong-coupling set all agree within 0.011 K with the independent folded calculation in [comparison.csv](comparison.csv). That agreement checks consistency between discretizations under the chosen settings. Both use the same input spectra.

**Why a smaller residual can hurt.** Unshifted power iteration tends toward the eigenvalue with largest magnitude. A residual test alone cannot tell whether it is the largest algebraically. In each of the 13 nonlocal traces, take the last positive sample before the sign switch. Changing just the residual tolerance from 0.01 to 10⁻⁶ made *all 13* power estimates negative. At those same points the largest algebraic eigenvalue remained above +1. A seven-dimensional Einstein-mode [regression test](../../tests/test_strong_coupling.py) isolates this behavior without material data.

**Reconstruction.** See the [EPW 5.7 isotropic matrix](https://github.com/QEF/q-e/blob/b4c5e8deeb7d1863e7553a87b45f8d22c21926a5/EPW/src/supercond_iso.f90#L1554-L1604) and [solver choices](https://github.com/QEF/q-e/blob/b4c5e8deeb7d1863e7553a87b45f8d22c21926a5/EPW/src/supercond.f90#L1272-L1318) as reference implementations. With N positive frequencies up to 500 meV, retain indices 1−N through N−1, including the unmatched last positive frequency. Define Dᵢ = |2i+1|, sᵢ = sign(2i+1) and Lᵢⱼ = q(|i−j|) using the transfer function above. Subtract μ* = 0.13 from every matrix element and also subtract sᵢ(Ls)ᵢ on the diagonal to form H. Replay the all-ones power iteration on H D⁻¹ with the original iteration limit of 500. For the direct check diagonalize the symmetric, similar matrix D⁻¹ᐟ² H D⁻¹ᐟ² and use its largest eigenvalue. The [EPW input reference](https://docs.epw-code.org/Inputs/Inputs.html#tc-linear-solver) also lists a LAPACK solver. Here we reconstructed the matrices in NumPy without running EPW.

These checks concern archived calculations. They cannot establish experimental temperatures or the impact on any published conclusions.

## Rebuild the data files

Use the [Materials Cloud v4 record](https://archive.materialscloud.org/records/0kqen-w8h90), file `EPW-screening.aiida` (7.8 GiB, published MD5 `3b172f4f0555f06cfa99e1c7e856c9bd`). Allow about 1.1 GiB of temporary space for its SQLite database. No AiiDA service is required.

```sh
python bench/strong_coupling/extract.py /path/to/EPW-screening.aiida --out rebuilt
```

The extractor checks the SHA-256 of each spectrum and trace array. The optional `script_sha256` identifies the creator's archived source at `repo/<digest>` within the ZIP. For this study we read the database and selected members by byte range and checked the extracted members, without downloading the entire archive.

**Data credit.** M. Bercx, S. Poncé, Y. Zhang, G. Trezza, A. Ghorbani Ghezeljehmeidan, L. Bastonero, J. Qiao, F. O. von Rohr, G. Pizzi, E. Chiavazzo and N. Marzari, [Charting the landscape of Bardeen-Cooper-Schrieffer superconductors in experimentally known compounds, v4](https://doi.org/10.24435/materialscloud:x2-ap), 2025. The selected spectra, extracted metadata and derived comparison tables in this directory are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include filtering, repacking arrays, trace diagnostics and new model calculations. The scripts follow the repository's MIT license.
