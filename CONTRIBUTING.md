# Contributing

Thanks for considering a contribution.

## Development setup

```bash
python3 -m venv .venv
. .venv/bin/activate
pip install -e . pytest
pytest -q
```

The full regression test needs `data/jarvis_supercon.json` (25 MB, included in the
repository). Without it, `test_t1_single` still runs and the batch tests are skipped.

## What is in scope

- Fixes to the chain in `zero_supercon/chain.py` (formulas are documented with
  their provenance in `docs/FORMULA_MAP.md`).
- New loaders for α²F datasets (`zero_supercon/sources.py`).
- Documentation, examples, and tests.

## Pull requests

- One change per PR; describe what you ran (`pytest -q` output).
- Keep the public API stable; add a note to `CHANGELOG.md` for user-visible changes.
- Tests must pass on Python 3.9, 3.10 and 3.12 (see `.github/workflows/tests.yml`).

## Issues

Please include the input values (`a`, `M`, `lam`, `wlog_K`), the observed and
expected output, and the Python/NumPy versions.

## Release process

1. Update `version` in `pyproject.toml` and `zero_supercon/__init__.py`.
2. Add a `CHANGELOG.md` entry.
3. Commit, tag `vX.Y.Z`, push the tag.
4. Archive the tagged release on Zenodo; put the DOI in `CITATION.cff` and `README.md`.
