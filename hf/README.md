# Hugging Face 发布包（dataset + Space）

## 结构

```
hf/
  dataset/               → sdoygb/zero-supercon-bench（dataset）
    README.md            数据集卡（license、字段、split、基准数字、边界）
    data/
      jarvis_features.csv      1058 行（含 split）
      measured_matches.csv     81 行
      full_me.csv              672 行
      results.json             全部指标
  space/                 → sdoygb/zero-supercon（static Space）
    README.md  index.html  style.css  app.js
  make_data.py           重新生成 dataset 的三张表
  upload.py              一条命令推两个仓库
```

## 已发布（2026-12-02）

- dataset：https://huggingface.co/datasets/sdoygb/zero-supercon-bench
- Space：https://huggingface.co/spaces/sdoygb/zero-supercon （static，RUNNING）

## 上传

```bash
cd ~/Downloads/Zero-Supercon
HF_TOKEN=hf_xxx python3 hf/upload.py
```

- token 只从环境变量读，不落盘；需要 write 权限。
- 先建 dataset 再建 space；两个都是 `exist_ok=True`，可重复跑。
- 成功后：
  - https://huggingface.co/datasets/sdoygb/zero-supercon-bench
  - https://huggingface.co/spaces/sdoygb/zero-supercon

## 发布后要补的

1. 在 `Zero-Supercon/README.md` 顶部加两行链接（dataset / Space）。
2. 在 `bench/README.md` 的“文件”节加 dataset 链接。
3. 把两个 URL 记进 `notes/zd/` 的调研笔记与项目记忆。
4. Space 是 static SDK，改完 `hf/space/` 后重跑 upload.py 即可更新。

## 校验

- `app.js` 的公式与 `zero_supercon/chain.py` 同源；Nb / MgB₂ / Pb 三个预设与 Python 输出一致
  （10.28/10.91、29.27/30.23、5.27/5.65）。
- dataset 三张表的行数：1058 / 81 / 672；split 747/160/151。
