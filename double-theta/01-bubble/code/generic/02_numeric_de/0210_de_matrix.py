#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0210_de_matrix.py —— general（E1≠E2）双 theta 无质量 bubble 步骤 2 入口。

实现已抽到两线共用驱动 01-bubble/code/b2t_de_matrix.py（DV 机制、preferred basis
强制、闭环判据、Euler/scaling 检查、ratracer reconstruct0 全在那里）；本文件只
选定 gen 线配置。用法与输出目录不变：
  python -X utf8 01-bubble/code/generic/02_numeric_de/0210_de_matrix.py
环境变量：B2T_DE_STAGE（缺省 02_de_de）、B2T_DE_OUT、B2T_RATRACER_THREADS、
B2T_RATRACER_TIMEOUT。"""

import os
import sys

sys.path.insert(0, os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..")))

from b2t_de_matrix import cli  # noqa: E402

if __name__ == "__main__":
    sys.exit(cli("gen"))
