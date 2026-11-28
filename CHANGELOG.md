# Changelog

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
