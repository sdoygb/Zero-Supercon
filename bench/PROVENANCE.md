# Provenance of the `Tc` column in JARVIS-SuperconDB

`data/jarvis_supercon.json` (1,058 rows, figshare record 21370572) ships `Tc`,
`lambda`, `wlog`, and `a2F`, but **not** the Coulomb pseudopotential `mu*` that
was used to compute `Tc`. This note recovers it from the shipped numbers and
states what follows for anyone comparing against the column.

## Result

For the 845 rows with `Tc > 0.05 K` and `lambda > 0.02`, the column is reproduced
to floating-point precision by

```
Tc = (wlog/1.2) * exp( -1.04*(1+lambda) / (lambda - mu*(1+0.62*lambda)) ),   mu* = 0.0850
```

* max `|Δ ln Tc|` = **8.5e-14** over 845 rows (constants `1.04` and the `wlog/1.2`
  prefactor held at their textbook values; only `mu*` fitted).
* the fit is not a three-parameter coincidence: with `A = 1.04` and the prefactor
  fixed, the single remaining parameter pins to `0.0850` and the residual is at
  machine level.

Published as a data note with a DOI:
<https://doi.org/10.5281/zenodo.24889399> (technical note, 2026-12-06).

This is an independent reproduction of the internal check stated as `Zb072`
命题 11.5 (that the library value is an Allen–Dynes computed value at
`mu* = 0.085`, exact to 0.0). Reproduce with

```bash
python3 bench/check_provenance.py     # writes bench/provenance.json
```

## Branches checked and ruled out

| Hypothesis | Test | Outcome |
|:--|:--|:--|
| Debye form `theta_D/1.45` instead of `wlog/1.2` | back-solve the implied `theta_D` and divide by the a2F cutoff | implied `theta_D/omega_max` scatters over 0.03–1.3 (median 0.35) — not a Debye temperature; prefactor fits `wlog/1.2` with factor 1.0000 |
| Allen–Dynes `f1, f2` corrections | apply them with `mu* = 0.1` | median ratio only moves 0.8844 → 0.9138; does not explain the gap |
| a different exponent constant | free `A` in the fit | `A = 1.05` with a compensating `mu* = 0.084`; with `A` fixed at the textbook 1.04 the fit is exact, so the difference is `mu*`, not `A` |

## Consequences

1. **The column is a computed value at one fixed `mu*`.** It is not experimental,
   and it is not a `mu* = 0.10` calculation. Comparing a model's `Tc` against it
   without fixing `mu*` measures the `mu*` choice, not the model.
2. **`mu*` dominates.** In this table `Δmu* = 0.01` moves `ln Tc` by 0.103
   (median), i.e. about 10% in `Tc` per 0.01. `mu* = 0.085` → `0.10` is a ~15%
   shift in `ln Tc`.
3. **A parameter-free route lands near 0.10, not 0.085.** The chain in
   `Zb072` §11 derives `mu*` from `(a, M)` alone and gives median `0.0997`
   (`[0.0974, 0.1022]` over these 845 rows). Hence the median ratio `0.8844` in
   `bench/results.json` is the distance between those two `mu*` values, not a
   formula error. At `mu* = 0.085` the same code reproduces the column exactly.
4. **Suggested provenance fix.** Record `mu*` (and the formula variant) in the
   dataset metadata. Without it, any downstream comparison inherits a silent
   12–15% systematic.

## Example rows

| jid | formula | lambda | wlog (K) | Tc column | Tc at `mu*=0.10` | Tc, derived `mu*` |
|:--|:--|--:|--:|--:|--:|--:|
| JVASP-16897 | MoN | 1.37 | 307 | 33.47 | 31.91 | 33.00 (`mu*=0.0895`) |
| JVASP-19821 | B2Mg (MgB2) | 0.70 | 846 | 32.69 | 29.01 | 29.27 (`mu*=0.0989`) |
| JVASP-36379 | B2Ca (CaB2) | 0.87 | 512 | 30.57 | 28.08 | 28.09 (`mu*=0.0999`) |

The last column is the same formula with the `mu*` that the chain derives from
lattice constant and mean ion mass; it is lower than the column because the
derived `mu*` is larger than 0.085.
