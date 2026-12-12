#!/usr/bin/env python3
"""同一约化成分下，JARVIS 不同结构记录的 Tc 计算值能差多少？"""
from collections import Counter, defaultdict
import json
from math import gcd
from pathlib import Path
import sys


def batch_rows(records):
    """与 batch_jarvis.py 共用筛选条件，保留原顺序和每条结构记录。"""
    return [r for r in records
            if r.get("Tc", 0) > 0.05 and r.get("lamb", 0) > 0.02
            and (r.get("atoms") or {}).get("elements")]


def group_by_composition(rows):
    """按最简整数比分组。原子顺序和晶胞倍数不影响分组。"""
    groups = defaultdict(list)
    for r in rows:
        counts = Counter(r["atoms"]["elements"])
        factor = gcd(*counts.values())
        key = tuple(sorted((el, n // factor) for el, n in counts.items()))
        groups[key].append(r)
    return groups


def warn_if_shared(rows):
    repeated = [g for g in group_by_composition(rows).values() if len(g) > 1]
    if repeated:
        print(f"Warning: {sum(map(len, repeated))} rows across {len(repeated)} shared "
              "compositions. A formula alone cannot identify a phase. Keep each "
              "jid and check its structure and stability. See examples/phase_spread.py.",
              file=sys.stderr)


def show_spread(rows, split):
    groups = group_by_composition(rows)
    repeated = [g for g in groups.values() if len(g) > 1]
    print(f"{len(rows)} rows, {len(groups)} compositions, {len(repeated)} shared")
    if not repeated:
        return

    # 同一组内按库中 Tc 排序，保留中间值，避免只展示两个极端结构。
    ordered = [sorted(g, key=lambda r: r["Tc"]) for g in repeated]
    largest = max(ordered, key=lambda g: g[-1]["Tc"] / g[0]["Tc"])
    ratio = largest[-1]["Tc"] / largest[0]["Tc"]
    print(f"Largest calculated Tc ratio = {ratio:.2f}x")
    for r in largest:
        print(f"  {r['jid']}  {split[r['jid']]:5}  {r['stability']:8}  "
              f"{r['Tc']:.6f} K  {' '.join(r['atoms']['elements'])}")


if __name__ == "__main__":
    ROOT = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(ROOT))
    from zero_supercon import load_jarvis

    rows = batch_rows(load_jarvis(ROOT / "data" / "jarvis_supercon.json"))
    split = json.loads((ROOT / "bench" / "data" / "split.json").read_text(encoding="utf-8"))
    print("Batch (Tc > 0.05 K, lambda > 0.02)")
    show_spread(rows, split)
    print("Stable subset of the same batch")
    show_spread([r for r in rows if r["stability"] == "stable"], split)
