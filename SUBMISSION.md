# Submission plan: JOSS

## Status of the JOSS pre-review gates (2026-11-28)

JOSS applies four "must meet" gates before review
(<https://joss.readthedocs.io/en/latest/submitting.html>). Current status:

| # | Gate | Status | Evidence / what is missing |
|--:|:--|:--|:--|
| 1 | Repository public **> 6 months**, active development across that period | **FAIL (timing)** | First commit `4e15acd` 2026-11-03; public page returns 200. Earliest eligible date: **2027-05-04**. |
| 2 | Demonstrated research impact (used in research; references in papers/preprints) | **PARTIAL** | Used to generate the Tc values of the 29 Zd preprints (Zenodo, 2026) and Zb072 §11; no external citation yet. Add a citation in a preprint/Zenodo metadata before submission. |
| 3 | Good open source practices (single-author: multiple indicators) | **PARTIAL → improved** | Tests + CI (`.github/workflows/tests.yml`), `CONTRIBUTING.md`, `CHANGELOG.md`, `CITATION.cff`, `AI_USAGE.md`, `paper.md` added. Still missing: a tagged GitHub release and a public issue/PR trail. |
| 4 | Iterative development over time (not one burst) | **FAIL (timing)** | Commits 2026-11-03 → 2026-11-23. Only time and continued development fix this. |

**Conclusion: do not submit before 2027-05-04.** A submission now would be desk
rejected on gates 1 and 4, and a rejection does not reset the clock.

## What to do between now and 2027-05

1. Push this commit and create a `v1.0.1` tag (needs a GitHub PAT; the local SSH
   agent is empty).
2. Create a GitHub release for the tag; archive it on Zenodo and put the DOI in
   `CITATION.cff`, `README.md` and `paper.md`.
3. Cite the software in the next Zd preprint (or in the Zenodo metadata of a Zd
   record) — this is the cheapest way to satisfy gate 2.
4. Use the issue tracker: open issues for the known limitations (strong coupling,
   phase identity, no chemical-formula route), and close them with commits. This
   creates the public iteration trail that gate 4 asks for.
5. Continue development in small commits over the coming months; do not squash the
   history.
6. On 2027-05-04: update `paper.md` (`date:` → submission date, add the archive
   DOI), then submit via <https://joss.theoj.org/papers/new>.

## Alternative venues (if a peer-reviewed paper is needed before May 2027)

| Venue | APC | Note |
|:--|--:|:--|
| JORS (Journal of Open Research Software) | £824 | Software Metapapers; no 6-month rule found; APC applies. |
| SoftwareX (Elsevier) | USD 1,920 | Software paper; APC applies. |
| Zenodo only | 0 | Citable DOI, no peer review. |

Recommendation: wait for JOSS (free, and the package will be stronger with a
public release and a citation), unless a 2026 publication is required.

## Files prepared in this commit

- `paper.md`, `paper.bib` — JOSS manuscript (date placeholder 2026-11-28).
- `CITATION.cff`, `CHANGELOG.md`, `CONTRIBUTING.md`, `AI_USAGE.md`.
- `.github/workflows/tests.yml` — CI on Python 3.9/3.10/3.12.
- `tests/test_regression.py` — pytest functions plus the standalone runner.
- `zero_supercon/chain.py` — NumPy 1.x/2.x compatibility.

## Verification run

```
$ pytest -q
3 passed
$ python3 tests/test_regression.py
T1 ok / T2 ok / T3 ok — 全部通过
```
