#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""score.py —— 给 Tc 预测打分（同一条口径，可复现）

输入：CSV，表头 `jid,pred_Tc`（预测值单位 K；<=0 或空表示「没有预测」）。
对照：JARVIS 库值 `Tc_db`（μ*=0.085 的计算值，不是实验）与重建的 81 条实测子集。

输出：中位比、四分位、[0.5,2] 覆盖率、ln 相关；按 split 分开；与基线（0.8844 / 0.9195）比较给判定。

用法：
  python3 bench/score.py preds.csv
  python3 bench/score.py preds.csv --json out.json
  python3 bench/score.py --template > preds_template.csv
  python3 bench/score.py --selftest          # 用库自身的预测复现基线
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REF = os.path.join(ROOT, "data", "batch_tc_table.csv")
SPLIT = os.path.join(HERE, "data", "split.json")
MEAS = os.path.join(HERE, "data", "measured_matches.json")
RESULTS = os.path.join(HERE, "results.json")

BASELINE = {"median": 0.8844, "within_0.5_2": 0.9195, "corr_ln": 0.9943, "n": 845}

# 链的常数（与 zero_supercon/chain.py 同源），用来把库自身的 Tc 精确重算一遍
A_BOHR = 0.529177210903
AK_F = (3.0 * math.pi ** 2) ** (1.0 / 3.0)
N0 = 0.3713
Q2 = 18.97
M_E = 1822.888486


def zero_tc(a: float, m_amu: float, lam: float, wl: float) -> float:
    """从 (a, M, λ, ω_log) 复算 Zero 链的 Tc；μ* 由 a、M 导出。"""
    e2h = 2.0 * (a / A_BOHR) / AK_F ** 2
    mu = N0 * 4.0 * math.pi * e2h / (Q2 + 4.0 * math.pi * e2h * N0)
    ms = mu / (1.0 + mu * math.log(AK_F * math.sqrt(m_amu * M_E / 2.0)))
    den = lam - ms * (1.0 + 0.62 * lam)
    return wl / 1.2 * math.exp(-1.04 * (1.0 + lam) / den) if den > 0 else 0.0


def load_ref():
    rows = {}
    with open(REF, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            try:
                db = float(r["Tc_db_K"]) if r["Tc_db_K"].strip() else 0.0
            except ValueError:
                db = 0.0
            try:
                tc = zero_tc(float(r["a_A"]), float(r["M_amu"]),
                             float(r["lam"]), float(r["wlog_K"]))
            except (ValueError, ZeroDivisionError):
                tc = 0.0
            rows[r["jid"]] = {"jid": r["jid"], "formula": r.get("formula", ""),
                              "tc_db": db, "tc_zero": tc}
    return rows


def load_split():
    with open(SPLIT, encoding="utf-8") as fh:
        return json.load(fh)


def load_meas():
    with open(MEAS, encoding="utf-8") as fh:
        d = json.load(fh)
    return {r["jid"]: float(r["tc_meas"]) for r in d.get("rows", [])}


def metrics(pred, target):
    pairs = [(p, t) for p, t in zip(pred, target) if p and t and p > 0 and t > 0]
    if len(pairs) < 3:
        return {"n": len(pairs)}
    r = [p / t for p, t in pairs]
    lp = [math.log(p) for p, _ in pairs]
    lt = [math.log(t) for _, t in pairs]
    mp, mt = st.mean(lp), st.mean(lt)
    cov = sum((a - mp) * (b - mt) for a, b in zip(lp, lt))
    sx = math.sqrt(sum((a - mp) ** 2 for a in lp))
    sy = math.sqrt(sum((b - mt) ** 2 for b in lt))
    q = st.quantiles(r, n=4)
    return {
        "n": len(pairs),
        "median": round(st.median(r), 4),
        "q25": round(q[0], 4),
        "q75": round(q[2], 4),
        "within_0.5_2": round(sum(1 for x in r if 0.5 < x < 2) / len(r), 4),
        "corr_ln": round(cov / (sx * sy), 4) if sx and sy else float("nan"),
    }


def score(preds: dict[str, float]):
    ref, split, meas = load_ref(), load_split(), load_meas()
    rows = []
    for jid, p in preds.items():
        r = ref.get(jid)
        if not r:
            continue
        rows.append({"jid": jid, "pred": p, "db": r["tc_db"], "split": split.get(jid, "?"),
                     "meas": meas.get(jid)})
    missing = sorted(set(ref) - set(preds))
    out = {"input_rows": len(preds), "matched": len(rows), "unknown_jid": missing[:10],
           "n_unknown": len(missing)}
    by_db = [r for r in rows if r["db"] > 0.05]
    out["vs_tc_db"] = metrics([r["pred"] for r in by_db], [r["db"] for r in by_db])
    out["by_split"] = {}
    for s in ("train", "val", "test"):
        sub = [r for r in by_db if r["split"] == s]
        out["by_split"][s] = metrics([r["pred"] for r in sub], [r["db"] for r in sub])
    m = [r for r in rows if r["meas"]]
    out["vs_measured"] = metrics([r["pred"] for r in m], [r["meas"] for r in m])
    # 与基线比较（只比 vs_tc_db：覆盖率更高且中位比更靠近 1 才算超过）
    got = out["vs_tc_db"]
    if "median" in got:
        better_cov = got["within_0.5_2"] > BASELINE["within_0.5_2"]
        closer = abs(got["median"] - 1) < abs(BASELINE["median"] - 1)
        out["verdict"] = {
            "baseline": BASELINE,
            "beats_baseline": bool(better_cov and closer),
            "coverage_better": bool(better_cov),
            "median_closer_to_1": bool(closer),
            "note": ("超过基线" if (better_cov and closer) else
                     "未超过基线（要同时满足：覆盖率更高、中位比更靠近 1）"),
        }
    return out


def read_csv(path: str) -> dict[str, float]:
    out = {}
    with open(path, encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        cols = {c.strip().lower(): c for c in (rd.fieldnames or [])}
        if "jid" not in cols or not ({"pred_tc", "pred", "tc", "prediction"} & set(cols)):
            raise SystemExit("CSV 需要表头 jid,pred_Tc")
        pc = next(cols[k] for k in ("pred_tc", "pred", "tc", "prediction") if k in cols)
        for r in rd:
            jid = (r.get(cols["jid"]) or "").strip()
            raw = (r.get(pc) or "").strip()
            if not jid:
                continue
            try:
                out[jid] = float(raw) if raw else 0.0
            except ValueError:
                out[jid] = 0.0
    return out


def show(res: dict) -> None:
    def line(tag, m):
        if "median" not in m:
            print(f"  {tag:10s} n={m['n']}")
            return
        print(f"  {tag:10s} n={m['n']:4d}  median={m['median']:.4f} "
              f"[{m['q25']:.4f},{m['q75']:.4f}]  [0.5,2]={m['within_0.5_2']:.4f}  ln_corr={m['corr_ln']:+.4f}")

    print(f"输入 {res['input_rows']} 行，对上 {res['matched']} 行；未识别的 jid {res['n_unknown']} 个")
    print("对照 JARVIS 库值（计算值，μ*=0.085）：")
    line("all", res["vs_tc_db"])
    for s in ("train", "val", "test"):
        line(s, res["by_split"][s])
    print("对照实测子集：")
    line("measured", res["vs_measured"])
    v = res.get("verdict")
    if v:
        print(f"\n判定：{v['note']}（基线 median={v['baseline']['median']}, "
              f"[0.5,2]={v['baseline']['within_0.5_2']}）")


def selftest() -> int:
    ref = load_ref()
    preds = {jid: r["tc_zero"] for jid, r in ref.items()}
    res = score(preds)
    m = res["vs_tc_db"]
    print(json.dumps(m, ensure_ascii=False))
    ok = (m["n"] == BASELINE["n"] and abs(m["median"] - BASELINE["median"]) < 5e-4
          and abs(m["within_0.5_2"] - BASELINE["within_0.5_2"]) < 5e-4
          and abs(m["corr_ln"] - BASELINE["corr_ln"]) < 5e-4)
    print("selftest", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="?")
    ap.add_argument("--json")
    ap.add_argument("--template", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        raise SystemExit(selftest())
    if a.template:
        print("jid,pred_Tc")
        for jid, r in sorted(load_ref().items()):
            print(f"{jid},{r['tc_zero']:.6g}")
        return
    if not a.csv:
        raise SystemExit("给一个 CSV，或用 --template / --selftest")
    res = score(read_csv(a.csv))
    show(res)
    if a.json:
        json.dump(res, open(a.json, "w"), ensure_ascii=False, indent=1)
        print("saved", a.json)


if __name__ == "__main__":
    main()
