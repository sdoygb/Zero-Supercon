# Does the interpolation check transfer to the gap equation?

In this panel, **6 of 23** workflows with a change below 0.5 K in the archived moment formula change by at least 0.5 K in the linearized isotropic gap equation (ME). Both calculations use the same spectra at each sampling density. Check the target observable on successive meshes before interpreting differences between methods.

| Cell | Previous → final mesh | Absolute EPW change (K) | Absolute ME change (K) | ME change with 0.5 K steps (K) |
|---|---|---:|---:|---:|
| Se₄ | 14³ → 18³ | 0.484 | 2.295 | 2.286 |
| Si₄ | 26³ → 32³ | 0.444 | 1.007 | 1.007 |
| N₆W₄ | 25²×4 → 32²×5 | 0.478 | 0.782 | 0.788 |
| C₂I₂Y₂ | 19²×6 → 23²×7 | 0.429 | 0.671 | 0.659 |
| NNi₃Zn | 17³ → 21³ | 0.425 | 0.614 | 0.612 |
| Nb₆Sn₂ | 12³ → 15³ | 0.140 | 0.507 | 0.508 |

Each of these six ME changes stays above 0.5 K at all ten stored broadenings on the default 1 K temperature grid. The other three comparable workflows have EPW changes of at least 0.5 K. Among them B₆Y exceeds 0.5 K in ME, while C₂Cl₂Y₂ and CuTe₂ fall below it. See [all 26 pairs](mesh_pairs.csv). Consecutive changes cannot establish a limiting value or bound the remaining error.

## Pair selection

* Start with the [28-workflow panel](README.md). Ge₂Nb₆ lacks the required interpolation links. Se₂Ta (6f21) has only one usable mesh at the final broadening. Include a separate In geometry (599f) as a control outside the panel.
* [meshes.csv](meshes.csv) lists 104 interpolation attempts in creation order within each workflow. Exclude 14 failed jobs and the 28 initial jobs with a different width. Keep 34 earlier and 28 final successful spectra. For each workflow the last success matches the final job by SHA-256, mesh and width. Two finer CuTe₂ attempts failed. The archived settings allow a final calculation even when the interpolation target was missed.
* Compare the last two successful meshes with the same first broadening per workflow. Electronic k and phonon q meshes change together, so their separate effects cannot be inferred. Use the historical **absolute** 0.5 K comparison here. This is a retrospective check of these data, independent of the stopping rule in newer plugin releases.
* The archived `allen_dynes` field is the [McMillan-style estimate](https://github.com/QEF/q-e/blob/qe-6.8/EPW/src/supercond.f90#L693-L719) without the two shape factors. Recomputing it from all 62 spectra agrees within 10⁻⁶ K. Use the [same ME and full AD definitions](README.md#independent-linearized-calculation) throughout, with numerical μ* = 0.13.

## Two outliers need a stability caveat

[coarse_modes.csv](coarse_modes.csv) links each calculation to its DFPT source via the original or relocated stash, structure and q grid. Before the EPW acoustic correction, 4 of 255 unweighted non-Γ irreducible points have a negative frequency. These are in CuTe₂ (1 of 8, minimum −25.25 cm⁻¹) and In (935b, 3 of 17, minimum −12.84 cm⁻¹). Γ translations are reported separately. Absence of a negative point on a sparse grid cannot establish stability.

The [fine-grid reconstruction](phonons/README.md) also finds negative eigenvalues after the acoustic correction. A [test of the archived spectra](phonons/SUPPORT.md) suggests that the legacy handling of these modes affected the spectral input. Treat both rows as numerical stress tests. The available data do not isolate a correction to Tc.

| Workflow | Matched meshes | ME range (K) | Full AD range (K) | ME / AD range |
|---|---:|---:|---:|---:|
| CuTe₂ · 46ce | 4 | 8.081–8.288 | 2.942–5.017 | 1.652–2.746 |
| In · 935b | 3 | 6.087–6.463 | 2.359–4.013 | 1.611–2.680 |

The first-width median ME / AD is 1.139 across all 28 workflows, 1.136 for the 23 below the EPW threshold and 1.126 for the 22 also free of reported negative non-Γ coarse points. With the illustrative Coulomb conversion the last value is 1.024. These are sensitivity checks on the same selected panel.

## Reproduce offline

From the repository root, run the following with NumPy. The first command regenerates [mesh_results.csv](mesh_results.csv) and [mesh_pairs.csv](mesh_pairs.csv) in a separate directory. The second command runs both the package and phonon tests with pytest.

```sh
python bench/strong_coupling/mesh.py --jobs 4 --out check
python -m pytest -q tests bench/strong_coupling/phonons
```

The 27 panel finals are in [spectra.npz](spectra.npz) by workflow UUID. The 35 additional arrays in [meshes.npz](meshes.npz) use interpolation calculation UUIDs. Both have 500 energy samples and ten density columns. To regenerate the input subset from a local copy of the original archive, run

```sh
python bench/strong_coupling/coarse_modes.py /path/to/EPW-screening.aiida
python bench/strong_coupling/mesh_inputs.py /path/to/EPW-screening.aiida
```

The direct mode sum comes from the file footer. The integrated λ uses the printed broadened spectrum. The columns ending in `without_tail_K` delete sampled bins below 1 cm⁻¹ (0.123984 meV). Deleting tails cannot remove particular source modes. The `min_soft_share` diagnostic concerns the part of the sub-1 meV bin sum supplied by centers below 1 meV. For a nonnegative Gaussian centered at or above 1 meV, its value at E ≤ b < 1 relative to the last bin b below 1 is at most exp(−[(1−E)²−(1−b)²]/σ²). Apply this to the entire density at b, subtract the resulting upper estimate from each lower bin, clip at zero and weight by 2/i. The code allows for printed precision. The Gaussian model and its limitations are discussed [here](phonons/SUPPORT.md).

Data and derived tables adapted from M. Bercx et al., [Materials Cloud v4](https://doi.org/10.24435/materialscloud:x2-ap), 2025, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [paper](https://doi.org/10.1103/sb28-fjc9) and [benchmark provenance](README.md).
