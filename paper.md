---
title: "Zero-Supercon: a closed α²F → T_c chain with a structure-derived Coulomb pseudopotential"
tags:
  - superconductivity
  - critical temperature
  - electron-phonon coupling
  - materials screening
  - Python
authors:
  - name: Guobin Ouyang
    affiliation: 1
affiliations:
  - name: Independent researcher, China
    index: 1
date: 2026-11-28
bibliography: paper.bib
---

# Summary

`Zero-Supercon` computes the superconducting critical temperature $T_c$ from an
Eliashberg spectral function $\alpha^2F(\omega)$ plus two structural numbers: the
lattice constant $a$ and the average ionic mass $M$. The chain is

$$
\alpha^2F(\omega)\ \longrightarrow\ (\lambda,\ \omega_{\log})
\ \longrightarrow\ \mu^*\ \longrightarrow\ T_c .
$$

The first and last steps are standard (Eliashberg theory, McMillan's formula and
the Allen--Dynes correction) and are implemented with NumPy only. When the input is
$\alpha^2F$, the chain also computes $\omega_2$ and applies the Allen--Dynes
correction factors $f_1,f_2$; when only $(\lambda,\omega_{\log})$ are given, it
returns the McMillan form (no $f_1,f_2$). The difference is a few percent on the
JARVIS set (median ratio 0.881 vs 0.914); the four-number interface cannot supply
$\omega_2$, so the two forms are reported separately. The middle step
is the reason the package exists: the Coulomb pseudopotential $\mu^*$ is computed
from $a$ and $M$ through a Thomas--Fermi-screened Coulomb kernel on a half-filled
cubic lattice, instead of being fixed to 0.1 or fitted per material. Once
$\alpha^2F$, $a$ and $M$ are supplied, the chain contains no adjustable parameter.

The implementation follows the derivation documented in the Zero library
(Zb072 §11) [@zb072; @zero_library]; every formula and its provenance is listed in
`docs/FORMULA_MAP.md`, and the article-level index is `docs/ZERO_SOURCES.md`. The two lattice constants used by the screened kernel
($N(0)=0.3713$ and $\langle q^2\rangle=18.97$, half filling) are fixed model
choices, not per-material fits; they are documented in the code and in the formula
map.

Validation on 845 entries of JARVIS-SuperconDB [@choudhary2023] gives a median
predicted/calculated ratio of 0.884, 91.95% of entries within a factor of two, and
a log-space correlation of 0.9943. Against the 81 experimental rows shipped in
`bench/data/measured_matches.json` (matched by composition to JARVIS) the median
ratio is 0.910, with 44.4% within a factor of two and a log correlation of
-0.098: the experimental target is itself noisy, and the
package is a screening aid, not a predictive method. `Zb072` §11.15 reports 74
MDR-matched entries with median 0.992; that match table is not shipped and its
statistics are not used above.

# Statement of need

Electron--phonon workflows routinely produce $\alpha^2F$ and then need a value of
$\mu^*$ to turn it into $T_c$. The common practice is to fix $\mu^*$ in the range
0.1--0.13, or to fit it per material. Either choice hides an input and makes the
result hard to reproduce or to compare across studies.

`Zero-Supercon` exposes the whole chain, including the $\mu^*$ step, in a package
small enough to be audited: NumPy is the only dependency, the public API is a
handful of functions, and every constant is annotated with its origin. A user can
vary the model assumptions (bare band versus an externally supplied
$\hat e^2$), run a single material or a batch, and compare the result with the
shipped validation table. The package does not compute $\alpha^2F$ from first
principles; it starts where those codes stop.

# State of the field

Eliashberg theory [@eliashberg1960; @carbotte1990] and its strong-coupling
corrections [@mcmillan1968; @allen1975] are the standard route from $\alpha^2F$ to
$T_c$. First-principles codes such as EPW [@giustino2017] compute $\alpha^2F$ and
$T_c$ but treat $\mu^*$ as a user-supplied input. `Zero-Supercon` is complementary
rather than a replacement: it takes $\alpha^2F$ as given, closes the $\mu^*$ step
with a documented model, and is intended for screening and for sensitivity studies
of that step.

# Software design

- Pure Python with a single runtime dependency (NumPy, tested on 1.x and 2.x).
- `ChainInput` / `ChainOutput` dataclasses and the functions `chain`,
  `chain_batch`, `moments_from_a2f`, `mu_hat`, `mu_star`, `allen_dynes`.
- Loaders `load_jarvis`, `from_jarvis` and `from_a2f` for data ingestion.
- The batch path is vectorized; 845 entries are processed in about a second.
- Constants are defined once, with comments giving their provenance; the only
  model-level choices are the two half-filled lattice constants named above.
- Tests: `T1` reproduces a single reference entry to $10^{-6}$; `T2` checks the
  batch statistics (845 entries); `T3` checks the two moments (837 recomputable
  entries). Continuous integration runs the suite on Python 3.9, 3.10 and 3.12.
- Limitations are stated in the README: mean-field $T_c$, the Allen--Dynes
  systematics above $\lambda\approx1.5$, one structure per row, and no route from
  a chemical formula to $\alpha^2F$.

# Research impact

The package was used to generate the $T_c$ values reported in the `Zd` series
(29 articles bundled in `papers/`, 52 in the Zero library; Zenodo, 2026) and in
`Zb072` §11. It has no external adopters yet.
The 845-entry validation is shipped as a regression test, so the numbers quoted
above can be reproduced with one command.

# Acknowledgements

The author thanks the maintainers of JARVIS-SuperconDB for releasing the dataset
under CC BY 4.0.

# AI usage disclosure

Generative AI (DeepSeek Harness, model `deepseek-v4.1-flash`) was used to draft
documentation, tests, CI configuration and parts of this manuscript. The author
reviewed and validated all AI-assisted outputs, ran the tests, and made the design
decisions.

# References
