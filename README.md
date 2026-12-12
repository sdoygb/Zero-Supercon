# Zero-Supercon

[![tests](https://github.com/sdoygb/Zero-Supercon/actions/workflows/tests.yml/badge.svg)](https://github.com/sdoygb/Zero-Supercon/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**从 α²F 到临界温度的一条零参数链。** 材料只提供声子谱与结构；库仑赝势 μ\*、X（ε_F/ω_D）、T_c 的其余部分全部由式子给出。

**在线演示**：[Hugging Face Space](https://huggingface.co/spaces/sdoygb/zero-supercon) ｜ **基准数据集**：[zero-supercon-bench](https://huggingface.co/datasets/sdoygb/zero-supercon-bench)

```
α²F(ω) ──→ (λ, ω_log) ──→ μ* ──→ T_c
            §11.13          导出自 (a, M) 的几何量
```


## 论文（Zd 系列，29 篇）

`papers/` 收录超导项目的正式推导篇 **Zd001–Zd029**（每篇附带关联脚本 `src/`、数据 `data/`、笔记 `notes/`）：
从舞台谱与两矩 $T_c$（Zd001–Zd003）、窗口与候选扫描（Zd010–Zd016），
到界面声子与形变势链（Zd017–Zd029）。

全部篇目已发布到 Zenodo（2026-11-23 批，DOI 见 [Zenodo 检索](https://zenodo.org/search?q=%22Zd%22&sort=newest)）。

## 安装

```bash
pip install -e .
```

依赖只有 `numpy`。

## 用法

```python
from zero_supercon import ChainInput, chain

inp = ChainInput(a=3.21, M_amu=15.3, lam=0.70, wlog_K=846.0)
out = chain(inp)
print(out.mu_star, out.Tc_K)      # 0.0989  29.68
```

从 α²F 算：

```python
import numpy as np
from zero_supercon import from_a2f, chain

omega = np.linspace(0.1, 100.0, 400)          # meV
a2f   = np.exp(-0.5 * ((omega - 40.0) / 12.0) ** 2)
out = chain(from_a2f(omega, a2f, a=3.0, M_amu=50.0))
```

批量（JARVIS-SuperconDB）：

```bash
python3 examples/batch_jarvis.py
# n=845  median=0.8844  [0.5,2]=0.920  corr(ln)=0.9943
```

### 可选的全谱计算

有完整的 α²F 时，可独立调用各向同性、偶频的线性化 Eliashberg 求解器。下面是一个人工谱，能量单位为 meV，温度单位为 K。

```python
import numpy as np
from zero_supercon import eliashberg_scan

omega = [0.75, 2.5, 7, 12, 24.5]
a2f = [0.01, 0.18, 0.72, 0.51, 0.0]
scan = eliashberg_scan(omega, a2f, np.arange(5, 35.1, 0.25), mu_star=0.10)
print(scan.Tc_K)  # 约 16.41 K
```

此处需要显式指定截断能量下的 μ*。只有温度网格上出现唯一的从上到下穿过 +1 的交点时才返回温度，否则 `Tc_K` 为 `None`。可查看 `scan.eigenvalues`，加密温度网格并增大 `n_matsubara` 检查收敛性。详见[方程、截断与收敛示例](docs/ELIASHBERG.md)。原有 `chain` 的行为不变。

## 两种 $T_c$ 形式（口径不同）

| 输入 | 形式 | 式子 |
|:--|:--|:--|
| 只给 $(\lambda,\ \omega_{\log},\ a,\ M)$ | McMillan（Zb072 式 11.11） | $T_c=(\omega_{\log}/1.2)\exp[-1.04(1+\lambda)/(\lambda-\mu^*(1+0.62\lambda))]$ |
| 给 $\alpha^2F$（自动算 $\omega_2$） | 完整 Allen–Dynes | $T_c=f_1f_2\cdot$ 上式 |

$f_1,f_2$ 需要 $\omega_2=[(2/\lambda)\int\alpha^2F\,\omega\,d\omega]^{1/2}$，它不是两矩之一——所以**四个数只够 McMillan 式**；完整 Allen–Dynes 必须从 $\alpha^2F$ 进。给 $\alpha^2F$ 时 `out.form == "Allen-Dynes"`，`out.f1`、`out.f2` 可查。

实测差（同一 837 条 JARVIS，同一 $\mu^*$；8 条 $\alpha^2F$ 采样含 NaN 未进）：

| 形式 | 中位比 | $[0.5,2]$ 内 | $\ln$ 相关 |
|:--|--:|--:|--:|
| McMillan | 0.881 | 0.919 | 0.9943 |
| 完整 Allen–Dynes | 0.914 | 0.890 | 0.9843 |

Nb 上差 6%（$10.28\to10.91\ \mathrm K$）。补 $f_1f_2$ 让中位更接近 1，但倍数内覆盖率略降——**不是纯改进，是口径选择**。下方 845 条回归表（0.884）用的是第一条路径（库里的 $\lambda$、$\omega_{\log}$ 字段），保持可复现。

## 输入的四个数

| 量 | 来源 | 说明 |
|:--|:--|:--|
| $\lambda$ | 电声耦合 | 由 α²F 算（式 11.13），或直接给 |
| $\omega_{\log}$ | 声子谱 | 同上 |
| $a$ | 结构 | 晶格常数（Å），通常取 $abc$ 平均 |
| $M$ | 成分 | 平均离子质量（u） |

**其余全部导出**：$\mu$、$\mu^*$、$\varepsilon_F/\omega_D$、$T_c$（这四个数给的是 McMillan 式；完整 Allen–Dynes 见上一节）。

## 精度（实测，非估计）

| 基准 | $n$ | 中位比 | $[0.5,2]$ 内 | $\ln$ 相关 |
|:--|--:|--:|--:|--:|
| 对 JARVIS 计算值 | 845 | 0.884 | 92.0% | 0.9943 |
| 对 SuperCon 实测（Zb072 MDR 匹配） | 74 | 0.992 | 52.7% | 0.243 |
| 对实测（本仓库可复现，`bench/`） | 81 | 0.910 | 44.4% | −0.098 |

> 74 条是 Zb072 §11.15 的 MDR 匹配，逐条匹配表没有落盘、本仓库无法复现；81 条是
> `bench/data/measured_matches.json`（按成分整数比匹配 JARVIS，vstanev1/SuperCon）。
> **两套不同源，数字不可互换**；paper.md 的实测句用可复现的 81 条。

**单条不确定度 ±2 倍（IQR [0.58, 1.88]）。** 这是筛选级精度，不是预测级。

## 覆盖范围

**能算的材料 = 有 α²F 的材料。** 当前公开数据里只有 1,058 条（本仓库的 `data/jarvis_supercon.json`）。

| 档 | 材料数 |
|:--|--:|
| 能算 | **1,051** |
| 只有声子、缺 λ | 26,413 |
| 只有结构 | $10^5$–$10^6$ |

## 公式与出处

每个式子都对应 Zero 库的一篇（`docs/FORMULA_MAP.md` 有完整对照）：

| 量 | 式子 | 出处 |
|:--|:--|:--|
| $\lambda,\ \omega_{\log}$ | $2\int\alpha^2F/\omega\,d\omega$ 等 | Zb072 式 (11.13) |
| $\mu$ | $N(0)\langle V_C\rangle_{\rm FS}$，$V_C=4\pi e^2/(q^2+\kappa^2)$ | Zb072 命题 11.9 |
| $\varepsilon_F/\omega_D$ | $(ak_F)\sqrt{M/2m_e}$ | Zb072 命题 11.11 |
| $\hat e^2=e^2/(at)$ | $2(a/a_B)/(ak_F)^2$ | Zb072 命题 11.12 |
| $\mu^*$ | $\mu/(1+\mu\ln(\varepsilon_F/\omega_D))$ | Zb072 命题 11.13 |
| $T_c$ | $(\omega_{\log}/1.2)\exp[-1.04(1+\lambda)/(\lambda-\mu^*(1+0.62\lambda))]$；给 $\omega_2$ 时再乘 $f_1f_2$ | Zb072 式 (11.11)＋Allen–Dynes |

## 数据

`data/jarvis_supercon.json` — JARVIS-SuperconDB（figshare [21370572](https://figshare.com/articles/dataset/JARVIS-SuperconDB/21370572)），1,058 条，含 α²F、λ、ω_log、结构。**库里的 `Tc` 列是 μ\*=0.085 的 Allen–Dynes 计算值**，由数据反解得到（845 条，最大 $|\Delta\ln T_c|=8.5\times10^{-14}$）；口径与排除的两种解释见 [bench/PROVENANCE.md](bench/PROVENANCE.md)。
`data/batch_tc_table.csv` — 本工具在全部 1,058 条上的输出（16 列）。
`data/window_isome.json` — 5 条 slab 模型谱（λ=3.35–4.66）上 IsoME 全谱 ME 与 McMillan／完整 AD 的对照（μ*=0.12）。

## 测试

```bash
pytest -q                          # 5 passed
python3 tests/test_regression.py   # 不装 pytest 也能跑
# T1 μ*=0.098930  Tc=29.680818 K
# T2 n=845 median=0.8844 [0.5,2]=0.920 corr=0.9943
# T4 α²F 路径：Tc = f1·f2·(McMillan 式)
# T5 库值 = McMillan(μ*=0.085)，对数残差 < 1e-9
# 全部通过
```

CI 在 Python 3.9／3.10／3.12 上跑同一套测试（`.github/workflows/tests.yml`）。

## 已知局限

1. **平均场**：$T_c$ 是平均场/交叉温度，有限谱上没有真正的相变。
2. **强耦合**：$\lambda>1.5$ 时 Allen–Dynes 形式有系统偏差（$\lambda\in[3,20)$ 的中位比降到 0.98）。
3. **相的身份**：同一化学式不同结构可差 74 倍，表里的每一行是**一个结构**，不是「这个材料」。
4. **不能从化学式直接算**：缺 α²F 就没有 λ，这一层本仓库不提供。

## 引用

- 软件：`CITATION.cff`（Zenodo DOI 待归档后补）。
- 方法：Zero 库 Zb072《规范场的动力学与耗散：横向模式数、逐点守恒与电阻为零的判据》§11。
- 软件论文：`paper.md`（JOSS 格式；投稿窗口见 `SUBMISSION.md`）。

## 开发

`CONTRIBUTING.md`（安装、测试、发布流程）、`CHANGELOG.md`、`AI_USAGE.md`（AI 使用披露）。

## 许可

MIT
