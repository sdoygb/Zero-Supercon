---
license: mit
task_categories:
- tabular-regression
language:
- en
tags:
- materials-science
- superconductivity
- critical-temperature
- benchmark
pretty_name: Zero-Supercon Tc benchmark
size_categories:
- 1K<n<10K
---

# Zero-Supercon Tc benchmark

A small, fixed-split benchmark for superconductivity critical-temperature ($T_c$) predictors.
It ships (a) α²F-derived features for 1,058 JARVIS-SuperconDB entries, (b) a rebuilt
experimental subset, and (c) two reference baselines: the two-moment (McMillan / full
Allen–Dynes) form and a full-spectrum Migdal–Eliashberg solve.

Companion code: [Zero-Supercon](https://github.com/sdoygb/Zero-Supercon) ·
Interactive demo: [Zero-Supercon Space](https://huggingface.co/spaces/sdoygb/zero-supercon)

## Files

| file | rows | contents |
|:--|--:|:--|
| `data/jarvis_features.csv` | 1,058 | jid, formula, elements, $a$ (Å), $M$ (u), $\lambda$, $\omega_{\log}$ (K), $\omega_2$ (K), $\mu^*$, $T_c$ from the database, McMillan $T_c$, full-AD $T_c$, split |
| `data/measured_matches.csv` | 81 | jid, formula, reduced composition, experimental $T_c$ (K) |
| `data/full_me.csv` | 672 | jid, $\lambda$, $\omega_{\log}$, full-spectrum ME $T_c$ (μ\*=0.10) |
| `data/results.json` | — | all benchmark metrics (overall and by split) |

## Split

Deterministic by `md5(jid) % 100`: **train** < 70, **val** 70–84, **test** ≥ 85.
Counts over the 1,058 rows: train 747 / val 160 / test 151.

## Targets and baselines

- **`Tc_db_K`** — the NIST JARVIS-SuperconDB value. **It is computed with McMillan–Allen–Dynes, not measured.**
- **`tc_meas_K`** — experimental (rebuilt from `Supercon_data.csv`, 16,414 rows; see caveats).
- **`Tc_mc_K`** — McMillan form with $\mu^*$ derived from $(a,M)$ (no per-material fit).
- **`Tc_ad_K`** — full Allen–Dynes (adds $\omega_2$, $f_1$, $f_2$).
- **`Tc_full_K`** — linearized Eliashberg (Matsubara, $N=150$, $\mu^*=0.10$), 672 rows, 390 with $T_c>0$.

### Reference numbers (from `results.json`)

| target | predictor | $n$ | median ratio | within $[0.5,2]$ | $\ln$ corr |
|:--|:--|--:|--:|--:|--:|
| `Tc_db` | McMillan | 845 | 0.8844 | 0.9195 | 0.9943 |
| `Tc_db` | full AD | 837 | 0.9138 | 0.8901 | 0.9843 |
| `Tc_db` | full ME (μ\*=0.10) | 390 | 1.0180 | 0.9769 | 0.9751 |
| `tc_meas` | McMillan | 81 | 0.9103 | 0.4444 | −0.0975 |
| `tc_meas` | full AD | 77 | 1.0491 | 0.4805 | −0.0976 |

## Caveats (please read before using)

1. **`Tc_db` is a computed target.** Training or evaluating on it measures agreement with
   a particular AD convention, not with experiment.
2. **The experimental subset is rebuilt.** It comes from `Supercon_data.csv` (16,414 rows,
   vstanev1/Supercon) matched by reduced composition; Zb072's 74-entry set used the MDR
   SuperCon datasheet (33,458 rows) and is not stored, so the two are not interchangeable.
3. **Polymorphs share one measured $T_c$.** Matching is by formula, not by structure phase.
4. **The full-ME baseline uses $\mu^*=0.10$** while `Tc_mc`/`Tc_ad` use the derived $\mu^*$.
   Compare within a row group, not across conventions.
5. **Screening level.** Do not report these numbers as predictive accuracy.

## Sources and citation

- JARVIS-SuperconDB: Choudhary et al., figshare [21370572](https://figshare.com/articles/dataset/JARVIS-SuperconDB/21370572).
- SuperCon: vstanev1/Supercon (NIMS-derived compilation).
- Model and benchmark: [Zero-Supercon](https://github.com/sdoygb/Zero-Supercon), MIT.
- Method: Zero library Zb072 §11 (structure-derived $\mu^*$).

```bibtex
@software{zero_supercon,
  title  = {Zero-Supercon: α²F to Tc with a structure-derived Coulomb pseudopotential},
  author = {Ouyang, Guobin},
  year   = {2026},
  url    = {https://github.com/sdoygb/Zero-Supercon}
}
```
