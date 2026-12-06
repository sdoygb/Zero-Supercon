#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""回归测试：本工具的输出必须与 Zero 库 Zb072 的落盘数值一致。

判据（数据来自 JARVIS-SuperconDB 与库内批量结果）：
  T1  单条 MgB2-like：μ* 与 Tc 复现
  T2  845 条批量：中位比 0.884438、[0.5,2] 内 91.95%、ln 相关 0.994334
  T3  α²F 两矩：837 条可重算，λ 中位 0.565079、ω_log 中位 158.352 K
  T4  α²F 路径补 ω_2 → f1、f2：Tc 必须是 McMillan 式乘 f1·f2

两种跑法：
  pytest -q                      # CI 用
  python3 tests/test_regression.py  # 不装 pytest 也能跑
"""
import functools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from zero_supercon import ChainInput, chain, load_jarvis, from_jarvis, from_a2f  # noqa: E402
from zero_supercon.chain import chain_batch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data", "jarvis_supercon.json")
HAS_DATA = os.path.exists(DATA)


@functools.lru_cache(maxsize=1)
def _batch():
    recs = load_jarvis(DATA)
    keep = [r for r in recs if r.get("Tc", 0) > 0.05 and r.get("lamb", 0) > 0.02]
    inputs = from_jarvis(keep, require_tc=False)
    tc, ms, det = chain_batch(inputs)
    return keep, inputs, tc, ms, det


def test_t1_single():
    """T1：单条 MgB2-like 的 μ* 与 Tc 逐位复现。"""
    out = chain(ChainInput(a=3.21, M_amu=15.3, lam=0.70, wlog_K=846.0))
    assert abs(out.mu_star - 0.098930) < 1e-6, f"μ*={out.mu_star}"
    assert abs(out.Tc_K - 29.680818) < 1e-4, f"Tc={out.Tc_K}"


def test_t2_batch():
    """T2：845 条批量的中位比、倍数内比例与 ln 相关。"""
    if not HAS_DATA:
        import pytest

        pytest.skip(f"缺数据 {DATA}")
    keep, inputs, tc, ms, det = _batch()
    db = np.array([r["Tc"] for r in keep])
    m = np.isfinite(tc) & (tc > 0) & (db > 0)
    ratio = tc[m] / db[m]
    med = float(np.median(ratio))
    frac = float(np.mean((ratio > 0.5) & (ratio < 2)))
    corr = float(np.corrcoef(np.log(tc[m]), np.log(db[m]))[0, 1])
    assert int(m.sum()) == 845, f"n={int(m.sum())}"
    assert abs(med - 0.884438) < 1e-6, f"median={med}"
    assert abs(frac - 0.919527) < 1e-6, f"frac={frac}"
    assert abs(corr - 0.994334) < 1e-6, f"corr={corr}"


def test_t3_moments():
    """T3：α²F 重算的条目数与两矩中位值。"""
    if not HAS_DATA:
        import pytest

        pytest.skip(f"缺数据 {DATA}")
    keep, inputs, tc, ms, det = _batch()
    inputs_a = from_jarvis(keep, use_a2f=True, require_tc=False)
    lam_a = np.array([x.lam for x in inputs_a])
    wl_a = np.array([x.wlog_K for x in inputs_a])
    assert len(inputs_a) == 837, f"n={len(inputs_a)}"
    assert abs(float(np.median(lam_a)) - 0.565079) < 1e-6, f"λ 中位={np.median(lam_a)}"
    assert abs(float(np.median(wl_a)) - 158.3519) < 1e-3, f"ω_log 中位={np.median(wl_a)}"


def test_t4_full_ad():
    """T4：给 α²F 时补 ω_2，Tc = f1·f2·(McMillan 式)。"""
    omega = np.linspace(0.1, 60.0, 600)
    a2f = np.exp(-0.5 * ((omega - 20.0) / 5.0) ** 2)
    full = chain(from_a2f(omega, a2f, a=3.3, M_amu=92.9))
    mc = chain(ChainInput(a=3.3, M_amu=92.9, lam=full.lam, wlog_K=full.wlog_K))
    assert full.form == "Allen-Dynes" and mc.form == "McMillan"
    assert np.isfinite(full.w2_K) and full.w2_K > 0
    assert abs(full.f1 - 1.081) < 5e-3 and abs(full.f2 - 1.015) < 5e-3, (full.f1, full.f2)
    assert abs(full.Tc_K - full.f1 * full.f2 * mc.Tc_K) < 1e-9
    assert full.Tc_K > mc.Tc_K


def test_t5_library_mustar():
    """T5：库里的 Tc 列 = McMillan(μ*=0.085)，逐条复现到机器精度。

    这是对 命题 11.5 的第二条独立实现：不反解，而是正向代入 μ*=0.085，
    看 845 条的对数残差是否为零。同时钉住导出 μ* 的中位 0.0997。
    """
    if not HAS_DATA:
        import pytest

        pytest.skip(f"缺数据 {DATA}")
    keep, inputs, tc, ms, det = _batch()
    lam = np.array([x.lam for x in inputs])
    wl = np.array([x.wlog_K for x in inputs])
    db = np.array([r["Tc"] for r in keep])
    m = np.isfinite(tc) & (tc > 0) & (db > 0)
    den = lam[m] - 0.085 * (1.0 + 0.62 * lam[m])
    assert (den > 0).all()
    tc_lib = wl[m] / 1.2 * np.exp(-1.04 * (1.0 + lam[m]) / den)
    worst = float(np.max(np.abs(np.log(tc_lib / db[m]))))
    assert worst < 1e-9, f"最大对数残差 {worst:.2e}"
    assert abs(float(np.median(ms)) - 0.099658) < 1e-4, f"μ* 中位={np.median(ms)}"


def main():
    ok = True
    for name, fn in (("T1", test_t1_single), ("T2", test_t2_batch),
                     ("T3", test_t3_moments), ("T4", test_t4_full_ad),
                     ("T5", test_t5_library_mustar)):
        if not HAS_DATA and fn is not test_t1_single:
            print(f"{name}  跳过：缺数据 {DATA}")
            continue
        try:
            fn()
            print(f"{name}  ok")
        except AssertionError as exc:
            print(f"{name}  FAIL: {exc}")
            ok = False
    print("\n全部通过" if ok else "\n有失败")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
