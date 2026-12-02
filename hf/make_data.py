#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_data.py —— 生成 Hugging Face dataset 的三张表

输出（hf/dataset/data/）：
  jarvis_features.csv   1058 行：jid、化学式、a、M、λ、ω_log、ω2、μ*、Tc_db、McMillan、AD、split
  measured_matches.csv  81 行：jid、化学式、成分、实测 Tc
  full_me.csv           672 行：jid、λ、ω_log、Tc_full（μ*=0.10）
  results.json          基准结果（从 bench/results.json 复制）
"""
from __future__ import annotations

import csv
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench"))

import build_benchmark as B  # noqa: E402
from zero_supercon import load_jarvis  # noqa: E402
from zero_supercon.sources import ATOMIC_MASS  # noqa: E402

OUT = os.path.join(ROOT, "hf", "dataset", "data")
os.makedirs(OUT, exist_ok=True)


def main():
    recs = load_jarvis(os.path.join(ROOT, "data", "jarvis_supercon.json"))
    meta = {r["jid"]: r for r in recs}
    formula = {}
    with open(os.path.join(ROOT, "data", "batch_tc_table.csv"), encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            formula[row["jid"]] = row["formula"]

    rows = B.rows_for_javis()
    with open(os.path.join(OUT, "jarvis_features.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["jid", "formula", "elements", "a_A", "M_amu", "lam", "wlog_K", "w2_K",
                    "mu_star", "Tc_db_K", "Tc_mc_K", "Tc_ad_K", "split"])
        for r in rows:
            m = meta[r["jid"]]
            els = m["atoms"]["elements"]
            a = float(np.mean(m["atoms"]["abc"]))
            mass = float(np.mean([ATOMIC_MASS[e] for e in els]))
            w.writerow([r["jid"], formula.get(r["jid"], ""), "+".join(els),
                        round(a, 6), round(mass, 6),
                        r["lam"], r["wlog_K"],
                        None if r["w2_K"] is None else round(r["w2_K"], 4),
                        round(r["mu_star"], 6), r["Tc_db"], r["Tc_mc"],
                        None if r["Tc_ad"] is None else round(r["Tc_ad"], 6),
                        B.split_of(r["jid"])])

    with open(os.path.join(ROOT, "bench", "data", "measured_matches.json"), encoding="utf-8") as fh:
        meas = json.load(fh)
    with open(os.path.join(OUT, "measured_matches.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["jid", "formula", "composition", "tc_meas_K"])
        for r in meas["rows"]:
            w.writerow([r["jid"], r["formula"], r["composition"], r["tc_meas"]])

    with open(os.path.join(ROOT, "bench", "data", "full_me.json"), encoding="utf-8") as fh:
        me = json.load(fh)
    with open(os.path.join(OUT, "full_me.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["jid", "lam", "wlog_K", "Tc_full_K", "ratio_full_over_mcmillan"])
        for r in me["rows"]:
            w.writerow([r["jid"], r["lam"], r["wlog_K"], r["Tc_full"], r["ratio"]])

    with open(os.path.join(ROOT, "bench", "results.json"), encoding="utf-8") as fh:
        res = json.load(fh)
    with open(os.path.join(OUT, "results.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)

    print("rows:", len(rows), "measured:", len(meas["rows"]), "full_me:", len(me["rows"]))
    print("written to", OUT)


if __name__ == "__main__":
    main()
