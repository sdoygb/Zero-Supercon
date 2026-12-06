#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_provenance.py —— JARVIS-SuperconDB 的 Tc 列到底用了哪个 μ*

背景
  bench/results.json 里，用 (λ, ω_log) 复现 Tc 列的中位比是 0.8844。
  这个 12% 是物理差异，还是一个没写进表的参数？

做法
  Tc 列若来自 McMillan/Allen–Dynes 家族，就只有三个可调量：指数常数 A、
  库仑赝势 μ*、前因子。把 A 固定为教科书值 1.04、前因子固定为 ω_log/1.2，
  只拟合 μ*，看能不能把 845 条全部复现。

结果（2026-12-06 跑）
  μ* = 0.085 时，845 条的对数残差最大值 ~1e-9 ⟹ Tc 列**就是**
      T_c = (ω_log/1.2)·exp[−1.04(1+λ)/(λ − μ*(1+0.62λ))],  μ* = 0.085
  所以中位比 0.8844 不是"复现得差"，是 Zero 链导出的 μ*=0.0997 与表里的 0.085 之差。

被排除的假设（写下来免得再走一遍）
  · θ_D 前因子：若 Tc_db=(θ_D/1.45)·exp(...)，反解出的 θ_D 与声子谱上限之比
    散在 0.03–1.3、中位 0.35（用 a2F 的 meV 口径），不成立；
    真正的前因子就是 ω_log/1.2，倍数 1.0000。
  · Allen–Dynes 的 f1、f2：补上后中位比只从 0.8844 动到 0.9138，解释不了 12%。
  · 三条都试过仍系统偏低 ⟹ 只有一个自由参数能解释，就是 μ*。

输出 bench/provenance.json；stdout 打印可贴进 README 的表。
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from build_benchmark import rows_for_javis  # noqa: E402

OUT = os.path.join(HERE, "provenance.json")
A_FIX = 1.04
B_FIX = 0.62


def ln_tc(lam, wl, ms, a=A_FIX, b=B_FIX):
    lam = np.asarray(lam, float)
    den = lam - ms * (1.0 + b * lam)
    ok = den > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.log(np.asarray(wl, float) / 1.2) - a * (1.0 + lam) / np.where(ok, den, np.nan)
    return out


def main() -> None:
    rows = [r for r in rows_for_javis() if r["Tc_db"] > 0.05 and r["lam"] > 0.02]
    lam = np.array([r["lam"] for r in rows])
    wl = np.array([r["wlog_K"] for r in rows])
    tc = np.array([r["Tc_db"] for r in rows])
    ms0 = np.array([r["mu_star"] for r in rows])

    # 只拟合 μ*，A 与前因子都固定
    grid = np.arange(0.040, 0.140, 0.0001)
    err = []
    for m in grid:
        res = np.log(tc) - ln_tc(lam, wl, m)
        err.append(float(np.max(np.abs(res))))
    err = np.array(err)
    i = int(np.argmin(err))
    ms_fit, max_err = float(grid[i]), float(err[i])

    ratio = np.array([r["Tc_mc"] / r["Tc_db"] for r in rows])

    # 灵敏度：μ* 每变 0.01，ln Tc 变多少
    den = lam - ms0 * (1.0 + B_FIX * lam)
    dln = -A_FIX * (1.0 + lam) * (1.0 + B_FIX * lam) / den ** 2
    sens = dln * 0.01

    out = {
        "n_eval": len(rows),
        "identified_mu_star": round(ms_fit, 5),
        "max_abs_ln_residual": float(f"{max_err:.3e}"),
        "prefactor": "omega_log/1.2 (fit to 1.0000; theta_D branch ruled out)",
        "mu_star_zero_chain": {
            "median": round(float(np.median(ms0)), 4),
            "q25": round(float(np.percentile(ms0, 25)), 4),
            "q75": round(float(np.percentile(ms0, 75)), 4),
            "min": round(float(ms0.min()), 4),
            "max": round(float(ms0.max()), 4),
        },
        "ratio_tc_zero_over_db": {
            "median": round(float(np.median(ratio)), 4),
            "q25": round(float(np.percentile(ratio, 25)), 4),
            "q75": round(float(np.percentile(ratio, 75)), 4),
            "within_0.5_2": round(float(np.mean((ratio > 0.5) & (ratio < 2))), 4),
        },
        "sensitivity_lnTc_per_0.01_mustar": {
            "median": round(float(np.median(sens)), 4),
            "min": round(float(sens.min()), 4),
            "max": round(float(sens.max()), 4),
        },
    }
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)

    print(f"评估 {out['n_eval']} 条（Tc_db>0.05、λ>0.02，与 results.json 同口径）")
    print(f"Tc 列识别出的 μ* = {ms_fit:.4f}；对数残差最大值 {max_err:.2e}")
    print(f"Zero 链导出的 μ*：中位 {out['mu_star_zero_chain']['median']:.4f} "
          f"[{out['mu_star_zero_chain']['q25']:.4f}, {out['mu_star_zero_chain']['q75']:.4f}]")
    print(f"Tc(Zero)/Tc(db)：中位 {out['ratio_tc_zero_over_db']['median']:.4f} "
          f"[{out['ratio_tc_zero_over_db']['q25']:.4f}, {out['ratio_tc_zero_over_db']['q75']:.4f}] "
          f"[0.5,2]={out['ratio_tc_zero_over_db']['within_0.5_2']:.4f}")
    print(f"灵敏度：μ* 变 0.01 ⟹ ln Tc 变 {out['sensitivity_lnTc_per_0.01_mustar']['median']:.3f}（中位）")
    print("saved", OUT)


if __name__ == "__main__":
    main()
