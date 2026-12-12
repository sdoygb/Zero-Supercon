# bench —— Tc 预测的一个小共同基准

> 目的：给"Tc 预测"一个可复现的共同靶子与固定 split，避免各自换数据集、换滤波、换 μ\* 后数字不可比。
> 性质：基准（不是新方法）。基准线只有两条：**两矩（McMillan／完整 Allen–Dynes）** 与 **全谱 ME**。
> 日期：2026-12-02

**在线版本**：数据已发布为 [zero-supercon-bench](https://huggingface.co/datasets/sdoygb/zero-supercon-bench)（HF dataset，三张表＋results.json）；交互演示见 [Space](https://huggingface.co/spaces/sdoygb/zero-supercon)。

## 强耦合补充基准

[Strong-coupling benchmark](strong_coupling/README.md) 从 Materials Cloud 的 250 条计算记录中选出
28 条首个展宽下 λ > 1.5 的谱，比较完整 Allen–Dynes 与线性化各向同性 Eliashberg 解。
算例包含十种展宽、匹配的 Debye 谱和库仑赝势口径检查。它独立于下面的固定划分，温度均为计算值。

## 数据与 split

| 集合 | 数量 | 用途 |
|:--|--:|:--|
| JARVIS-SuperconDB（本仓库 `data/jarvis_supercon.json`） | 1,058（845 条 $T_c>0.05$） | 计算值靶子（**不是实测**） |
| 其中进全谱 ME（`bench/data/full_me.json`，μ\*=0.10） | 672（$T_c^{\rm ME}>0$ 的 390） | 第二条基准线 |
| 实测（`bench/data/measured_matches.json`） | 81 行 / 62 个成分 | 实验靶子 |
| 固定 split（`bench/data/split.json`） | train 747 / val 160 / test 151 | `md5(jid)%100`：<70 / 70–84 / ≥85 |

**实测集的来源与差别.** 由 `Supercon_data.csv`（16,414 行，vstanev1/Supercon）按成分整数比匹配 JARVIS 得 **81 行 / 62 成分**。Zb072 的 **74 条**用的是 MDR SuperCon（33,458 行）的 `Tc (of this sample) recommended`，那张匹配表没有落盘、无法逐条复现；本基准的 81 条与它**不同源**，数字不可直接互换。

## 基准线怎么算

- **McMillan（四个数）**：$\mu^*$ 由 $(a,M)$ 导出（Zero 链），$T_c=(\omega_{\log}/1.2)\exp[-1.04(1+\lambda)/(\lambda-\mu^*(1+0.62\lambda))]$。
- **完整 Allen–Dynes**：同一 $\mu^*$，补 $\omega_2$ 与 $f_1,f_2$（需要 $\alpha^2F$）。
- **全谱 ME**：Zd022 的线性化 Eliashberg（Matsubara，$N=150$，$\mu^*=0.10$），来自 `full_me.json`；只覆盖 672 条（其中 390 条 $T_c>0$）。

跑：

```bash
python3 bench/build_benchmark.py     # 重新生成 data/split.json 与 results.json
```

## 结果（2026-12-02，`results.json`）

### 1. JARVIS 845 条，靶子是库里的计算值（$\mu^*$ 导出）

| 预测 | $n$ | 中位比 | $[0.5,2]$ | $\ln$ 相关 |
|:--|--:|--:|--:|--:|
| McMillan（四数） | 845 | 0.8844 | 0.9195 | 0.9943 |
| 完整 Allen–Dynes（$\alpha^2F$） | 837 | 0.9138 | 0.8901 | 0.9843 |

分 split：train 0.8739 / val 0.8938 / test 0.8892（McMillan，中位比）——三段的水平一致，说明 split 没有把难例集中到某一段。

### 2. 全谱 ME 子集 390 条，同一 $\mu^*=0.10$，靶子仍是库值

| 预测 | $n$ | 中位比 | $[0.5,2]$ | $\ln$ 相关 |
|:--|--:|--:|--:|--:|
| McMillan | 390 | 0.8063 | 0.9949 | 0.9981 |
| 完整 AD | 390 | 0.8242 | 0.9897 | 0.9947 |
| 全谱 ME | 390 | 1.0180 | 0.9769 | 0.9751 |

**读法**：三者在同一 $\mu^*$ 下比较，ME 最接近库值；McMillan／AD 的 $\sim0.81$ 是**口径差**（库值用的是更低的 $\mu^*$ 与 AD 形式），不是误差。这也说明"拿库值当靶子"时，$\mu^*$ 的选择比公式本身更能移动中位数。

### 3. 实测 81 条（62 成分），靶子是实验

| 预测 | $n$ | 中位比 | $[0.5,2]$ | $\ln$ 相关 |
|:--|--:|--:|--:|--:|
| McMillan（导出 $\mu^*$） | 81 | 0.9103 | 0.4444 | −0.0975 |
| 完整 AD | 77 | 1.0491 | 0.4805 | −0.0976 |

实测∩全谱 ME（46 条）：McMillan 1.1355、AD 1.3246、ME 1.5766（中位比）。

**读法（必须写）**：在这个重建的 81 条上，$\ln$ 相关是**负的**；Zb072 用 MDR 74 条记录的相关是 $+0.243$。两者不可比——匹配源不同、样本不同。**这组数字的作用是提醒"实测靶子本身很吵"，不是给任何方法打分**。

## Tc 列的口径（读上面的数字之前先看这一节）

库里的 `Tc` 是 Allen–Dynes **计算值**，并且逐条用的是 **μ\* = 0.085**——由 845 条反解，对数残差最大值 8.5e-14（`bench/check_provenance.py`）。因此第 1 节的 0.8844 不是「复现精度」，而是 **Zero 链导出的 μ\*（中位 0.0997）与库值 0.085 之差**：在这张表上 μ\* 每变 0.01，Tc 变约 10%。把 μ\* 固定成 0.085，同一份代码逐条精确复现库值。三种解释（θ_D 前因子、f1/f2 修正、换指数常数）都已被排除，见 [PROVENANCE.md](PROVENANCE.md)。

## 边界（用之前先读）

1. **库里的 $T_c$ 是计算值**（NIST 用 McMillan–Allen–Dynes 算的），不是实验。在它上面比较，学到的是"某个 $\mu^*$ 下的 AD"，不是物理。
2. **实测集是重建的**（81 条），与 Zb072 的 MDR 74 条不同源；不要把这里的相关系数与论文里的互换。
3. **全谱 ME 只覆盖 672 条**（$T_c>0$ 的 390 条），且用 $\mu^*=0.10$；与导出 $\mu^*$ 的两条线不同口径。
4. 同一化学式有多个结构时，实测按式匹配会给每个结构同一个 $T_c$——这是"式≠相"的老问题（Zb072 §11.11），基准里没有解决。
5. 这是筛选级基准：任何"预测级"声明都要另给独立验证集。

## 文件

| 文件 | 说明 |
|:--|:--|
| `build_benchmark.py` | 一键重建 split 与结果 |
| `data/split.json` | jid → train/val/test |
| `data/measured_matches.json` | 81 行实测匹配（jid、formula、composition、tc_meas） |
| `data/full_me.json` | 672 行 Zd022 全谱 ME（μ\*=0.10） |
| `results.json` | 全部指标（整体与分 split） |
