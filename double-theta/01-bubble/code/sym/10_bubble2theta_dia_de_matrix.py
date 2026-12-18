#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""10_bubble2theta_dia_de_matrix.py —— sym（E1==E2 对角折入）双 theta 无质量 bubble
步骤 2 入口：在认证的 14 主积分基上装配数值 DE。

实现与 gen 线共用 01-bubble/code/b2t_de_matrix.py（DV 机制、preferred basis 强制、
闭环判据、Euler/scaling 检查、ratracer reconstruct0）；本文件只选定 sym 线配置。
输入：07 的 formal 导出（stage 缺省 07_de_de，含 userSystem/ibp.kira、
integral_map.tsv、usermi_map.tsv、ratracer_set.txt、manifest 相位）、
reduction/bubble/symbubble/masters_t3.tsv（认证 14 主积分）、
scale_degrees.tsv（09 产出）、work/deriv.tsv（08 产出，缺失时本脚本自动补跑）。
输出：reduction/bubble/symbubble/de/{de_matrices.tsv,euler_check.tsv,de_report.txt,work/}
用法：python -X utf8 01-bubble/code/sym/10_bubble2theta_dia_de_matrix.py
环境变量：B2T_DE_STAGE、B2T_DE_OUT、B2T_RATRACER_THREADS、B2T_RATRACER_TIMEOUT。"""

import os
import sys

sys.path.insert(0, os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..")))

from b2t_de_matrix import cli  # noqa: E402

if __name__ == "__main__":
    sys.exit(cli("sym"))
