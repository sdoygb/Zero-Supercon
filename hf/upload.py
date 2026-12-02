#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""upload.py —— 把 hf/dataset 与 hf/space 推到 Hugging Face

用法（不要把手写 token 存进任何文件）：
  HF_TOKEN=hf_xxx python3 hf/upload.py

仓库：
  dataset  sdoygb/zero-supercon-bench
  space    sdoygb/zero-supercon      （static SDK，无需构建）

先决条件：token 有 write 权限，且当前账号已登录（whoami 200）。
"""
from __future__ import annotations

import os
import sys

from huggingface_hub import HfApi

DATASET = "sdoygb/zero-supercon-bench"
SPACE = "sdoygb/zero-supercon"
HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    token = os.environ.get("HF_TOKEN")
    if not token:
        print("请设置 HF_TOKEN（write 权限）", file=sys.stderr)
        return 2

    api = HfApi(token=token)
    me = api.whoami()
    print("logged in as", me.get("name"))

    api.create_repo(DATASET, repo_type="dataset", exist_ok=True)
    api.upload_folder(
        folder_path=os.path.join(HERE, "dataset"),
        repo_id=DATASET,
        repo_type="dataset",
        commit_message="Zero-Supercon Tc benchmark (fixed split, 1058 JARVIS entries + measured subset)",
    )
    print("dataset:", f"https://huggingface.co/datasets/{DATASET}")

    api.create_repo(SPACE, repo_type="space", space_sdk="static", exist_ok=True)
    api.upload_folder(
        folder_path=os.path.join(HERE, "space"),
        repo_id=SPACE,
        repo_type="space",
        commit_message="Zero-Supercon α²F → Tc calculator (static)",
    )
    print("space:", f"https://huggingface.co/spaces/{SPACE}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
