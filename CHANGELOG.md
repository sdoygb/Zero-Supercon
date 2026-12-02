# Changelog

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
