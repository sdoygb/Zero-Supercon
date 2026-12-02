#!/usr/bin/env python3
"""对照：读 IsoME.jl 格式的 α²F，算 (λ, ω_log, ω_2, μ*, T_c)。

IsoME 的 a2f 文件：第 1 列是频率（THz），后面各列是不同展宽下的 α²F。
默认取第 15 个 α²F 列（IsoME 自带 Nb 样例的 ind_smear=15）。

同时打印两种形式：
  · McMillan（只给两矩，Zb072 式 11.11）
  · 完整 Allen–Dynes（补 ω_2 与 f1、f2）

用法：
    python3 examples/bench_isome_a2f.py <a2f> <a_angstrom> <M_amu> [ind_smear]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from zero_supercon import ChainInput, chain, from_a2f  # noqa: E402

THZ_TO_MEV = 4.135667696


def load_isome_a2f(path, ind_smear=15):
    rows = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                continue
    data = np.array(rows)
    return data[:, 0] * THZ_TO_MEV, data[:, ind_smear]


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        return 1
    path, a, mass = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    ind = int(sys.argv[4]) if len(sys.argv) > 4 else 15

    omega, a2f = load_isome_a2f(path, ind)
    out = chain(from_a2f(omega, a2f, a=a, M_amu=mass))
    mc = chain(ChainInput(a=a, M_amu=mass, lam=out.lam, wlog_K=out.wlog_K))

    print(f"lambda   = {out.lam:.4f}")
    print(f"wlog     = {out.wlog_K:.1f} K")
    print(f"w2       = {out.w2_K:.1f} K")
    print(f"mu       = {out.mu:.4f}")
    print(f"mu*      = {out.mu_star:.4f}")
    print(f"form     = {out.form}  (f1={out.f1:.3f}, f2={out.f2:.3f})")
    print(f"Tc(McMillan)      = {mc.Tc_K:.2f} K")
    print(f"Tc(full Allen-Dynes) = {out.Tc_K:.2f} K")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
