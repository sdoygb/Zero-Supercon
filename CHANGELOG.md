# Changelog

## Unreleased — 2026-12-06

- Add optional `eliashberg_scan` for full-spectrum linearized isotropic
  calculations with explicit μ*, signed frequency pairs and an inspectable
  temperature trace. The original chain and benchmark data are unchanged (#1).

- `bench/PROVENANCE.md` + `bench/check_provenance.py`: the `Tc` column of
  JARVIS-SuperConDB is the Allen–Dynes expression at `mu* = 0.085` (max
  `|Δln Tc|` = 8.5e-14 over the 845 entries with `Tc > 0.05 K`). The note rules
  out a `theta_D/1.45` prefactor and the `f1,f2` corrections, and states that
  the median ratio 0.8844 in `results.json` is the difference between the
  derived `mu*` (0.0997) and the library's 0.085, not a formula error.
- T5 test: forward reproduction at `mu* = 0.085` (residual `< 1e-9`) and the
  derived `mu*` median `0.0997`.
- `bench/README.md`: a "Tc 列的口径" section so the 0.8844 is not read as an
  accuracy score.

## 1.1.0 — 2026-12-02

- **完整的 Allen–Dynes**：新增 `omega2_from_a2f`、`ad_corrections`；`ChainInput.w2_K`
  给了就乘 `f1·f2`，`ChainOutput` 增 `w2_K/f1/f2/form`。
- `from_a2f` 与 `from_jarvis(use_a2f=True)` 自动算 `ω_2`，走完整 AD；
  只给 `(λ, ω_log)` 的四数链仍是 McMillan 式（Zb072 式 11.11），回归数字不变。
- 新增 T4 测试：`Tc == f1·f2·T_c^McMillan`。
- README/FORMULA_MAP 写明两种形式的口径与实测差（837 条：0.881→0.914）。

## 1.0.1 — 2026-11-28

- Tests converted to pytest functions (the standalone
  `python3 tests/test_regression.py` runner still works).
- Continuous integration on Python 3.9/3.10/3.12 (`.github/workflows/tests.yml`).
- NumPy 1.x/2.x compatibility for the trapezoidal rule (`trapezoid`/`trapz`).
- Added `paper.md`, `paper.bib`, `CITATION.cff`, `CONTRIBUTING.md` and the
  AI-usage disclosure.

## 1.0.0 — 2026-11-03

- Initial release: α²F → (λ, ω_log) → μ* → T_c chain, JARVIS loader, batch API,
  regression tests and the 845-entry validation table.
