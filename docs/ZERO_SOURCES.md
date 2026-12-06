# Where each claim comes from

The toolkit implements one chain. The physics behind that chain is spread over the
Zero library: `Zb072` §11 for the chain itself, and the `Zd` series for the inputs
and for the limits of the two-moment form. This file is the article-level index:
article → proposition → code → data. The formula-level index is
[`FORMULA_MAP.md`](FORMULA_MAP.md).

## 1. The implemented chain (`Zb072` §11)

| Step | `Zb072` | Code |
|:--|:--|:--|
| $T_c$ from the same lattice spectrum (van Hove at half filling) | 命题 11.2 | — (motivation) |
| $T_c\propto\omega_D$ at weak coupling; the prefactor $2e^{\gamma}/\pi$ | 命题 11.3, 11.3′ | — |
| $T_c$ as the temperature at which the §9 protection closes | 命题 11.4 | — |
| The library $T_c$ is an Allen–Dynes **computed** value ($\mu^*=0.085$) | 命题 11.5 | `data/jarvis_supercon.json` |
| Same $(\lambda,\omega_{\log})$, $\mu^*\to0$ limit differs by ×7.94 | 命题 11.6 | — |
| The two forms are not the same function (inverse-solve gives 0.338) | 命题 11.7 | — |
| Thomas–Fermi identity $N(0)V_C(q\to0)\equiv1$ | 命题 11.8 | — |
| $\mu=N(0)\langle V_C\rangle_{\rm FS}$ | 命题 11.9 | `chain.mu_hat` |
| Inversion of the library $\mu^*$ | 命题 11.10 | — |
| $\varepsilon_F/\omega_D=(ak_F)\sqrt{M/2m_e}$ | 命题 11.11 | `chain.chain` |
| $\hat e^2=2(a/a_B)/(ak_F)^2$ | 命题 11.12 | `chain.chain` |
| $\mu^*=\mu/(1+\mu\ln(\varepsilon_F/\omega_D))$ | 命题 11.13 | `chain.mu_star` |
| End-to-end on 845 JARVIS entries: median 0.884, 92.0% within ×2 | 命题 11.14 | `tests/test_regression.py` T2 |
| 74 measured entries: median 0.992 (external MDR match) | 命题 11.15 | not reproducible here — see §4 |
| Throughput and scale | 命题 11.16 | `chain.chain_batch` |
| $T_c$ formula, moments | 式 (11.11), (11.13) | `chain.allen_dynes`, `chain.moments_from_a2f` |

Supporting propositions outside §11: $k_F=(3\pi^2)^{1/3}$ and the spectrum
(`Zb005`), $e^2=4\pi\alpha$ (`Zb036` 定理 4.1/5.3), $m_p/m_e=1836.153$ (`Zb065`
定理 1.1), zero resistance as the §9 gate (`Zb072` §9).

## 2. Where the inputs come from (the `Zd` series)

The chain takes $\alpha^2F$, $a$ and $M$ as given. The `Zd` articles derive what
those numbers mean and what they can be computed from; the toolkit does **not**
compute $\alpha^2F$ from first principles, and that boundary is set by `Zd020`.

| Question the toolkit leaves to the articles | Article | Result used here |
|:--|:--|:--|
| Why three numbers ($\lambda,\omega_{\log},a,M$) close the chain | `Zd001`, `Zd002` 命题 2.1–2.4 | $\mu^*=\mu^*(a,M)$; $T_c=T_c(\lambda,\omega_{\log},a,M)$ |
| Where $\omega_{\log}$ and $N(0)$ come from | `Zd020` | $\Phi\leftarrow E_b(R)$; $N(0)\leftarrow$ band; $\lambda\leftarrow g=(D/a)\sqrt{\hbar/2M\omega}$ |
| The deformation potential behind $g$ | `Zd014`, `Zd021`, `Zd024` | $D=\beta R_0t$; $D/t$ is not a bond-length exponent |
| Whether two moments are enough | `Zd022` | stable spectra $\lambda<1.5$: $\pm3\%$; $\lambda>1.5$: no stable spectra (3 of 190) |
| Strong-coupling end where AD is extrapolation | `Zd023` | AD underestimates by 40–50% at $\lambda=3.3$–4.7, ×2.5 at $\lambda>10$ |
| Interface-phonon scale and the $\omega_d/\Gamma$ anchor | `Zd034` | self-consistent $T_c$ for MoC |
| Normalisation of a supercell coupling | `Zd031` | per-cell relative displacement |
| The 300 K window and why the data table is empty | `Zd003`, `Zd007` | $\omega_{\log}\ge1073$–$1101$ K; wedge correlation $-0.775$ |
| The three knobs on $T_c$ | `Zd004` | $\alpha<\tfrac12$, van Hove, flat band |
| Layer division and lifetime gates | `Zd005`, `Zd006` | $g\ge0.3$–$0.8$ eV; $E_a\ge1.26$ eV |

The `papers/` directory here bundles 29 `Zd` articles; the Zero library holds 52
(`Zd001`–`Zd052`). The chain in §11 is independent of the `Zd` series: the `Zd`
articles use it, not the other way round.

## 3. What the package does not do, by construction

| Not included | Why | Pointer |
|:--|:--|:--|
| $\alpha^2F$ from first principles | the bridge is scaling, not values | `Zd020` (值要键能数据/第一性) |
| Validated $T_c$ for $\lambda\gtrsim1.5$ | no stable spectra in the data at that coupling | `Zd022` §, `Zd023` |
| Phase identity | one structure per row; same formula can differ by ×74 | `Zd007`, `Zb072` §11.11 |
| Chemical formula → structure | no route | README limitations |
| Full Eliashberg solver | two-moment path only | `Zd022` has the solver (`数据`), not in this package |

## 4. Data provenance and counts

| Set | Count | Source | Reproducible here? |
|:--|--:|:--|:--|
| JARVIS-SuperconDB | 1,058 | figshare 21370572 (`data/jarvis_supercon.json`) | yes |
| … with $T_c>0.05$ | 845 | same | yes (`bench/results.json`) |
| … with $\alpha^2F$ moments | 837 | same | yes |
| … with full-spectrum ME | 672 (390 with $T_c^{\rm ME}>0$) | `bench/data/full_me.json` (Zd022 solver, $\mu^*=0.10$) | yes |
| Measured, reconstructed | 81 rows / 62 compositions | `vstanev1/Supercon` CSV matched by composition, `bench/data/measured_matches.json` | yes |
| Measured, MDR | 74 | MDR SuperCon (DOI 10.48505/nims.4487), match table not saved | **no** |

The 74-row MDR match in `Zb072` 命题 11.15 and the 81-row reconstruction in
`bench/` are **different data sets** (different sources, different matching). Their
statistics cannot be interchanged.

## 5. Numbers quoted in `paper.md` and where they live

| Number | Source |
|:--|:--|
| 845 entries, median 0.8844, 91.95% within ×2, $\ln$ corr 0.9943 | `bench/results.json` → `jarvis_all/all/Tc_mc` |
| 837 entries, median 0.9138 | same → `Tc_ad` |
| 81 measured rows, median 0.9103, 44.4% within ×2, $\ln$ corr −0.0975 | same → `measured/all/Tc_mc` |
| 74 measured rows, median 0.992, corr 0.243 | `Zb072` 命题 11.15 (external; table not shipped) |
| $\mu^*=0.0997$ median on 845 | `Zb072` 命题 11.14; reproduced by T2 |

## 6. Maintenance

When a formula or a proposition changes, update this file, `FORMULA_MAP.md` and
the test that pins the number. The tests T1–T4 pin the values; this file pins the
provenance.
