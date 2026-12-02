#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_benchmark.py —— 超导 Tc 的共同基准：固定 split ＋ 两条基准线

数据（都在本目录 data/ 下，或用环境变量替换）：
  · jarvis_supercon.json   1058 条 JARVIS-SuperconDB（α²F、λ、ω_log、结构、Tc 列）
  · measured_matches.json  81 条（62 个成分）与实验 Tc 的匹配（Supercon_data.csv 16,414 行）
  · full_me.json           672 条 Zd022 的全谱 ME 结果（μ*=0.10）

两条基准线：
  1. 两矩：McMillan（4 个数）与完整 Allen–Dynes（α²F 给 ω₂）；μ* 由 (a,M) 导出。
  2. 全谱 ME：Zd022 的线性化 Eliashberg（μ*=0.10），只覆盖 672 条。

固定 split：md5(jid) % 100 → train <70，val 70–84，test ≥85。
输出：data/split.json、results.json；stdout 打印 README 用的表。
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from zero_supercon import ChainInput, chain, load_jarvis  # noqa: E402
from zero_supercon.chain import ad_corrections, allen_dynes, omega2_from_a2f  # noqa: E402
from zero_supercon.sources import ATOMIC_MASS  # noqa: E402

JARVIS = os.path.join(ROOT, "data", "jarvis_supercon.json")
MEASURED = os.path.join(HERE, "data", "measured_matches.json")
FULLME = os.path.join(HERE, "data", "full_me.json")
SPLIT = os.path.join(HERE, "data", "split.json")
RESULTS = os.path.join(HERE, "results.json")


def split_of(jid: str) -> str:
    h = int(hashlib.md5(jid.encode()).hexdigest(), 16) % 100
    return "train" if h < 70 else ("val" if h < 85 else "test")


def metrics(pred, target):
    pred = np.asarray(pred, float)
    target = np.asarray(target, float)
    m = np.isfinite(pred) & np.isfinite(target) & (pred > 0) & (target > 0)
    if m.sum() < 3:
        return {"n": int(m.sum())}
    r = pred[m] / target[m]
    return {
        "n": int(m.sum()),
        "median": round(float(np.median(r)), 4),
        "q25": round(float(np.percentile(r, 25)), 4),
        "q75": round(float(np.percentile(r, 75)), 4),
        "within_0.5_2": round(float(np.mean((r > 0.5) & (r < 2))), 4),
        "corr_ln": round(float(np.corrcoef(np.log(pred[m]), np.log(target[m]))[0, 1]), 4),
    }


def rows_for_javis():
    recs = load_jarvis(JARVIS)
    out = []
    for r in recs:
        els = (r.get("atoms") or {}).get("elements") or []
        if not els or any(e not in ATOMIC_MASS for e in els):
            continue
        a = float(np.mean(r["atoms"]["abc"]))
        M = float(np.mean([ATOMIC_MASS[e] for e in els]))
        x = np.array(r.get("a2F_original_x") or [], float)
        y = np.array(r.get("a2F_original_y") or [], float)
        w2 = None
        if x.size >= 3 and np.all(np.isfinite(x)) and np.all(np.isfinite(y)):
            w2 = omega2_from_a2f(x, y, float(r["lamb"]))
        o = chain(ChainInput(a=a, M_amu=M, lam=float(r["lamb"]), wlog_K=float(r["wlog"]), w2_K=w2))
        lam, wl, ms = float(r["lamb"]), float(r["wlog"]), o.mu_star
        mc10 = allen_dynes(lam, wl, 0.10)
        ad10 = mc10 * float(np.prod(ad_corrections(lam, wl, 0.10, w2))) if w2 and np.isfinite(w2) else None
        out.append({"jid": r["jid"], "formula": r.get("formula") or "", "Tc_db": float(r["Tc"]),
                    "lam": lam, "wlog_K": wl, "w2_K": w2, "mu_star": ms,
                    "Tc_mc": o.Tc_K if o.form == "McMillan" else o.Tc_K / (o.f1 * o.f2),
                    "Tc_ad": o.Tc_K if o.form == "Allen-Dynes" else None,
                    "Tc_mc10": mc10, "Tc_ad10": ad10})
    return out


def join_me(rows):
    with open(FULLME, encoding="utf-8") as fh:
        me = {r["jid"]: r for r in json.load(fh)["rows"]}
    n = 0
    for r in rows:
        m = me.get(r["jid"])
        r["Tc_me"] = float(m["Tc_full"]) if m else None
        n += bool(m)
    return n


def main():
    rows = rows_for_javis()
    keep = [r for r in rows if r["Tc_db"] > 0.05]
    n_me = join_me(rows)

    with open(MEASURED, encoding="utf-8") as fh:
        meas = {r["jid"]: r for r in json.load(fh)["rows"]}
    for r in rows:
        r["Tc_meas"] = meas.get(r["jid"], {}).get("tc_meas")

    split = {}
    for r in rows:
        s = split_of(r["jid"])
        split[r["jid"]] = s
        r["split"] = s
    json.dump(split, open(SPLIT, "w"), indent=1)

    def table(sub, target, preds):
        out = {}
        for name in preds:
            out[name] = metrics([r[name] for r in sub if r.get(target) and r.get(name) is not None],
                                [r[target] for r in sub if r.get(target) and r.get(name) is not None])
        return out

    res = {"meta": {"date": "2026-12-02",
                    "split": "md5(jid)%100: train<70, val<85, test>=85",
                    "mu_star_4num": "derived from (a,M)",
                    "mu_star_full_me": 0.10,
                    "note": "Tc_db is the NIST AD-computed value, not experiment; measured_matches is the experimental subset."}}
    res["counts"] = {"jarvis": len(rows), "with_Tc_db": len(keep), "with_full_me": n_me,
                     "with_measured": sum(1 for r in rows if r.get("Tc_meas")),
                     "split": {s: sum(1 for r in rows if r["split"] == s) for s in ("train", "val", "test")}}

    jarvis_eval = [r for r in rows if r["Tc_db"] > 0.05 and r["lam"] > 0.02]
    me_eval = [r for r in rows if r.get("Tc_me") is not None and r["Tc_me"] > 0]
    meas_eval = [r for r in rows if r.get("Tc_meas")]
    meas_me = [r for r in meas_eval if r.get("Tc_me") is not None and r["Tc_me"] > 0]

    res["jarvis_all"] = {"all": table(jarvis_eval, "Tc_db", ["Tc_mc", "Tc_ad"]),
                         "by_split": {s: table([r for r in jarvis_eval if r["split"] == s], "Tc_db", ["Tc_mc", "Tc_ad"])
                                      for s in ("train", "val", "test")}}
    res["jarvis_full_me"] = {"all": table(me_eval, "Tc_db", ["Tc_mc10", "Tc_ad10", "Tc_me"]),
                             "by_split": {s: table([r for r in me_eval if r["split"] == s], "Tc_db",
                                                   ["Tc_mc10", "Tc_ad10", "Tc_me"])
                                          for s in ("train", "val", "test")}}
    res["measured"] = {"all": table(meas_eval, "Tc_meas", ["Tc_mc", "Tc_ad"]),
                       "by_split": {s: table([r for r in meas_eval if r["split"] == s], "Tc_meas", ["Tc_mc", "Tc_ad"])
                                    for s in ("train", "val", "test")},
                       "with_full_me": table(meas_me, "Tc_meas", ["Tc_mc10", "Tc_ad10", "Tc_me"])}
    json.dump(res, open(RESULTS, "w"), ensure_ascii=False, indent=1)

    def show(tag, t):
        print(f"\n## {tag}")
        for k, v in t.items():
            if "n" in v:
                print(f"  {k:10s} n={v['n']:4d} med={v.get('median')} [{v.get('q25')},{v.get('q75')}] "
                      f"[0.5,2]={v.get('within_0.5_2')} corr={v.get('corr_ln')}")

    print("counts:", res["counts"])
    show("JARVIS all (target Tc_db)", res["jarvis_all"]["all"])
    show("JARVIS full-ME subset (target Tc_db)", res["jarvis_full_me"]["all"])
    show("measured 81 (target experiment)", res["measured"]["all"])
    show("measured ∩ full-ME", res["measured"]["with_full_me"])
    print("\nsaved", RESULTS)


if __name__ == "__main__":
    main()
