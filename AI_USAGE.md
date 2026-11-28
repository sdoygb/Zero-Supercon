# AI usage disclosure

JOSS requires authors to disclose the use of generative AI. This file records it
for the software and for `paper.md`.

## Tools and models

- DeepSeek Harness (agent harness), model `deepseek-v4.1-flash`, 2026-11.

## Where it was used

- Refactoring the regression script into pytest functions and adding the CI
  workflow.
- NumPy 1.x/2.x compatibility fix for the trapezoidal rule.
- Drafting `README` additions, `CONTRIBUTING.md`, `CHANGELOG.md`, `CITATION.cff`
  and the text of `paper.md`.

## Human review

The author reviewed and edited all AI-assisted outputs, ran the tests
(`pytest -q`, three passing tests), verified the numerical output against the
stored tables, and made the design decisions (the chain, the two half-filled
lattice constants, the public API and the scope).

## Not AI-generated

The derivation of the chain, the dataset, the validation numbers and the decision
to submit are the author's.
