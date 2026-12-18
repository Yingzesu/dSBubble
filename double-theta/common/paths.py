#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""paths.py -- 统一路径配置加载器（通用，不含任何路径值）。

任务根目录不写死：本加载器在 common/ 下，故根＝自身所在目录的上级，
按此推出后读取同目录 paths.cfg（KEY = VALUE，'#' 注释）。配置值里
绝对路径（盘符 X: 或开头 '/'）原样保留；其余相对任务根解析为本机路径。
换机 / 整体搬迁项目零改动；挪数据目录只改 paths.cfg。

用法（脚本开头先回溯到任务根、把 common/ 挂上 sys.path）：
    import os, sys
    _TASK_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
    from paths import PATHS, P
    PATHS["RES_GEE_CDE"]      # 或  P("RES_GEE_CDE")

任务根回溯的相对级数（".." 个数）＝脚本相对根的深度；挪脚本只改这一处。
"""
import os

_HERE = os.path.dirname(os.path.abspath(__file__))   # .../common
_ROOT = os.path.dirname(_HERE)                        # 任务根目录（common/ 的上级）
_CFG = os.path.join(_HERE, "paths.cfg")


def _is_abs(v):
    # 盘符绝对路径（F:/...）或 POSIX 绝对路径（/root/...，WSL）
    return v.startswith("/") or (len(v) >= 2 and v[1] == ":")


def load(cfg=_CFG, root=_ROOT):
    raw = {}
    with open(cfg, encoding="utf-8") as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line or "=" not in line:
                continue
            k, v = line.split("=", 1)
            raw[k.strip()] = v.strip()
    out = {"PROJECT_ROOT": root}   # 根由加载器从自身位置推出，不写进配置
    for k, v in raw.items():
        out[k] = v if _is_abs(v) else os.path.normpath(os.path.join(root, v))
    return out


PATHS = load()


def P(key):
    return PATHS[key]


if __name__ == "__main__":
    for k in sorted(PATHS):
        print("%-16s %s" % (k, PATHS[k]))
