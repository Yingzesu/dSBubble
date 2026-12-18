#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0505_transport.py —— 05 之四：词和展开（纯代数）＋论文 GPL 印刷式精确对表。

管线位置：check_04_cde_paper_mlchi3 第 05 步之四（输运）。上游输入：
  05_epsform.wl → results_temp/05_epsform_mlchi3/residues_eps.m（17×17 f 帧
  逐 native 字母留数，δ=7 有理；ResiduesXYu＝已合并 xy 7 字母 u 块 10×10）；
  04_boundary.py（import 复用：kappa_acb 数值闭式、W_numeric 有理 W 阵）。

方法（ε-form dlog CDE 的解析解＝代数词和，不做任何数值积分）：
  - ε-form DE df/dt＝ε·Σ_a R_a dlog L_a 的解＝路径有序指数的 Dyson 展开；
    dlog 字母拉回两段路径（γ:(0,0)→(0,V)→(U,V)，v 段先、u 段矩阵居左），
    迭代积分＝G 词（论文 3644–3655 式有限词和），全程有理矩阵链乘＋常数
    多项式，无积分、无 sympy 展开。
  - 段核字典（论文 3630–3639）：u 段字母 {0,−1,1/v,−1/v}↔{R̃_u,R̃_{1+u},
    R̃_{1−uv},R̃_{1+uv}}；v 段字母 {0,1,−1}↔{R̃_v,R̃_{1−v},R̃_{1+v}}；
    R̃_v＝R_x+R_y+R_{x+y}（dlog x＝du/u+dv/v 的 dv/v 部分，论文 3502 行）。

检查项：
  [c4x] 7 个吹胀核（17×17 合并的 u 块 10×10）逐元恒等论文印刷矩阵
        （manuscript 行，δ=7 有理转录）；
  [t0] 边界 κ 乘子（论文 3666 生成函数、3674–3699 表）vs 04 闭式
        kappa_acb 的 ε-数值残差（ε=10⁻²/10⁻³ 两点，残差应按 ε² 衰减；
        纯 acb 闭式求值，非积分）；
  [t1] f⁽¹⁾ 十分量 vs 论文 1949–1963 行印刷式；
  [t2] f⁽²⁾ 十分量＋f⁽³⁾ 接触 1,2,3 vs 论文 3714–3802 行印刷式；
        （f⁽³⁾ GPL 分量 4..10 的转录对表在续段追加。）
  对表口径：双方都化到 {(u-词, v-词): 常数多项式} 基（同变量 G 乘积按
  shuffle 代数归一），逐词逐系数精确有理相等。

常数代数：生成基 {log2, iπ, ζ2, ζ3}，π²＝6ζ₂；δ＝7（Fraction）。
边界：17 维 f 帧＝(b_u[1..10], H1: b_u[4..10])；[t0]–[t2] 只涉 u 块，
与 H1 无关（核为 u-首块上三角，u 行不受 v 列边值影响）。

输出：results_temp/05_transport_mlchi3/{transport_run.log, wordsum.json,
      checks.tsv}（wordsum.json＝词和系数表，06 装配输入）。
退出码：0 全部通过；2 任一检查失败。
"""

import os
import sys
import json
import time
import re
from fractions import Fraction

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_TASK_ROOT = os.path.normpath(os.path.join(_SCRIPT_DIR, "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
sys.path.insert(0, _SCRIPT_DIR)

from paths import PATHS  # noqa: E402

from flint import acb, arb, ctx  # noqa: E402

import importlib.util  # noqa: E402
_b04_spec = importlib.util.spec_from_file_location(
    "b04", os.path.join(_SCRIPT_DIR, "0504_boundary.py"))
b04 = importlib.util.module_from_spec(_b04_spec)
_b04_spec.loader.exec_module(b04)

DELTA = Fraction(7)
NROW = 17
NORD = 3          # 词和截断阶（f⁽⁰⁾..f⁽³⁾）
_RAT_RE = re.compile(r"[+-]?\d+(?:/\d+)?")


# ::Chapter:: 一、residues_eps.m 解析＋xy 合并＋7 段核装配

NATIVE_KEYS = ["ss11", "P1", "P2", "ss11+P1", "ss11-P1",
               "ss11+P2", "ss11-P2", "P1+P2"]
XY_KEYS = ["x", "y", "1-x", "1+x", "1-y", "1+y", "x+y"]
KERN_KEYS = ["u", "v", "1+u", "1-uv", "1+uv", "1-v", "1+v"]


def _assoc_span(txt, key):
    """取 \"key\" -> <|...|> 的 Association 值文本（含嵌套配对）。"""
    i = txt.find('"' + key + '"')
    if i < 0:
        raise ValueError("缺键 " + key)
    j = txt.find("->", i) + 2
    while txt[j] in " \n\r\t":
        j += 1
    if txt[j:j + 2] != "<|":
        raise ValueError(key + " 值非 Association")
    depth, p = 0, j
    while p < len(txt):
        if txt[p:p + 2] == "<|":
            depth += 1
            p += 2
            continue
        if txt[p:p + 2] == "|>":
            depth -= 1
            p += 2
            if depth == 0:
                return txt[j:p]
            continue
        p += 1
    raise ValueError(key + " Association 不闭合")


def _matrix_after(span, key):
    """Association 段内 \"key\" -> {{...}} 矩阵文本。"""
    i = span.find('"' + key + '"')
    if i < 0:
        raise ValueError("段内缺字母键 " + key)
    j = span.find("->", i)
    k = span.find("{", j)
    depth, p = 0, k
    while p < len(span):
        if span[p] == "{":
            depth += 1
        elif span[p] == "}":
            depth -= 1
            if depth == 0:
                return span[k:p + 1]
        p += 1
    raise ValueError("矩阵不闭合 " + key)


def _parse_matrix(block):
    """Mathematica 矩阵文本 {{a,b,..},...} → [[Fraction,...]]（全元有理自检）。"""
    s = re.sub(r"\s+", "", block)
    if not (s.startswith("{{") and s.endswith("}}")):
        raise ValueError("矩阵形状异常: " + s[:60])
    inner = s[1:-1]
    rows, depth, start = [], 0, 0
    for i, ch in enumerate(inner):
        if ch == "{":
            if depth == 0:
                start = i
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                rows.append(inner[start + 1:i])
    if not rows:
        raise ValueError("空矩阵")
    out = []
    for r in rows:
        ents = []
        for e in r.split(","):
            if not _RAT_RE.fullmatch(e):
                raise ValueError("非有理矩阵元: " + e)
            ents.append(Fraction(e))
        out.append(ents)
    if len({len(r) for r in out}) != 1:
        raise ValueError("矩阵行宽不一")
    return out


def parse_residues_m(path):
    """residues_eps.m → (RF: 8 字母×17×17, XYu: 7 字母×10×10)。"""
    txt = open(path, encoding="utf-8").read()
    RF = {k: _parse_matrix(_matrix_after(_assoc_span(txt, "ResiduesF"), k))
          for k in NATIVE_KEYS}
    XYu = {k: _parse_matrix(_matrix_after(_assoc_span(txt, "ResiduesXYu"), k))
           for k in XY_KEYS}
    for k in NATIVE_KEYS:
        if len(RF[k]) != NROW or len(RF[k][0]) != NROW:
            raise ValueError("RF " + k + " 非 17×17")
    for k in XY_KEYS:
        if len(XYu[k]) != 10 or len(XYu[k][0]) != 10:
            raise ValueError("XYu " + k + " 非 10×10")
    return RF, XYu


def _m_add(*Ms):
    """有理矩阵逐元求和。"""
    n, m = len(Ms[0]), len(Ms[0][0])
    return [[sum(M[i][j] for M in Ms) for j in range(m)] for i in range(n)]


def merge_xy(RF):
    """[c4] 合并公式（epsform 已对论文 RTU/RTV 验证）→ 7 xy 字母 17×17。"""
    return {
        "x": [[-v for v in row] for row in
              _m_add(RF["P1"], RF["ss11+P1"], RF["ss11-P1"], RF["P1+P2"])],
        "y": [[-v for v in row] for row in
              _m_add(RF["P2"], RF["ss11+P2"], RF["ss11-P2"], RF["P1+P2"])],
        "1-x": [list(r) for r in RF["ss11+P1"]],
        "1+x": [list(r) for r in RF["ss11-P1"]],
        "1-y": [list(r) for r in RF["ss11+P2"]],
        "1+y": [list(r) for r in RF["ss11-P2"]],
        "x+y": [list(r) for r in RF["P1+P2"]]}


def build_kernels(RXYm):
    """7 段核（论文 pp-uv 映射 3501–3505）：{核名: 17×17 Fraction}。"""
    return {"u": RXYm["x"],
            "v": _m_add(RXYm["x"], RXYm["y"], RXYm["x+y"]),
            "1+u": RXYm["x+y"],
            "1-uv": RXYm["1-x"],
            "1+uv": RXYm["1+x"],
            "1-v": RXYm["1-y"],
            "1+v": RXYm["1+y"]}


def check_merge(RXYm, XYu):
    """Python 端合并 u 块 vs 导出 ResiduesXYu 逐元恒等（[c4x-0]）。"""
    bad = []
    for k in XY_KEYS:
        for i in range(10):
            for j in range(10):
                if RXYm[k][i][j] != XYu[k][i][j]:
                    bad.append((k, i + 1, j + 1))
    return bad


# ::Chapter:: 二、[c4x] 论文吹胀矩阵印刷件（δ=7 有理转录）＋对表

def _printed_kernels():
    """论文 3512/3527/3542/3557/3572/3587/3602 行印刷矩阵（δ 符号转录→
    δ=7 Fraction；首因子 1/2 或 1/4 已并入）。"""
    d = DELTA
    Z = Fraction(0)

    def scaled(rows, fac):
        return [[Fraction(x) * fac for x in row] for row in rows]

    RTU = scaled([
        [4*d, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 4*d, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 4*d, 0, 0, 0, 0, 0, 0, 0],
        [d, 0, 0, 2*d, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 4*(d+1), 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 2*d, 2*d, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 4*(d+2), 0, 0, 0],
        [0, 0, 0, 0, 0, 0, -2*d, 2*d, 0, 0],
        [0, -d, 0, 0, 4*d, 0, 0, 0, 2*d, 0],
        [0, 0, -d, 0, 0, 0, -4*d, 0, 0, 2*d]], Fraction(1, 2))
    RTV = [
        [2*d, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 2*d, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 2*d, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 2*d, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 2*(d+1), 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 2*(d+1), 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 2*(d+2), 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 2*(d+2), 0, 0],
        [0, 0, 0, 0, 2*d, -2*d, 0, 0, 2*d, 0],
        [0, 0, 0, 0, 0, 0, -2*d, -2*d, 0, 2*d]]
    R1muv = scaled([
        [Z, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, Z, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, Z, 0, 0, 0, 0, 0, 0, 0],
        [-d, 0, 0, -2*d, -d*(d+2), d*d, 0, 0, 0, 0],
        [-2, 0, 0, -4, -2*(d+2), 2*d, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, d-2, -d, -2*(d+4), -2*d, -2, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [-d, d, 0, -2*d, -4*d, 0, -2*d*(d+4), -2*d*d, -2*d, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]], Fraction(1, 4))
    R1puv = scaled([
        [Z, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, Z, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, Z, 0, 0, 0, 0, 0, 0, 0],
        [-d, 0, 0, -2*d, d*(d+2), -d*d, 0, 0, 0, 0],
        [2, 0, 0, 4, -2*(d+2), 2*d, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, -1, 0, 0, 2-d, d, -2*(d+4), -2*d, 2, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [d, d, 0, 2*d, -4*d, 0, 2*d*(d+4), 2*d*d, -2*d, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]], Fraction(1, 4))
    R1mv = scaled([
        [Z, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, Z, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, Z, 0, 0, 0, 0, 0, 0, 0],
        [d, 0, 0, -2*d, d*d, -d*(d+2), 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [2, 0, 0, -4, 2*d, -2*(d+2), 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, -d, d-2, -2*d, -2*(d+4), 2, 0],
        [-d, -d, 0, 2*d, 0, 4*d, 2*d*d, 2*d*(d+4), -2*d, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]], Fraction(1, 4))
    R1pv = scaled([
        [Z, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, Z, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, Z, 0, 0, 0, 0, 0, 0, 0],
        [d, 0, 0, -2*d, -d*d, d*(d+2), 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [-2, 0, 0, 4, 2*d, -2*(d+2), 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, -1, 0, 0, d, 2-d, -2*d, -2*(d+4), -2, 0],
        [d, -d, 0, -2*d, 0, 4*d, -2*d*d, -2*d*(d+4), -2*d, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]], Fraction(1, 4))
    R1pu = [
        [-2*d, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, -2*d, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, -2*d, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, -d, -d, 0, 0, 0, 0],
        [0, 0, 0, 0, -d, -d, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, -d, d, 0, 0],
        [0, 0, 0, 0, 0, 0, d, -d, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
    return {"u": RTU, "v": RTV, "1+u": R1pu, "1-uv": R1muv,
            "1+uv": R1puv, "1-v": R1mv, "1+v": R1pv}


def check_kernels(KERN):
    """[c4x] 7 核 u 块（行/列 1..10）逐元恒等印刷件。"""
    bad = []
    printed = _printed_kernels()
    for k in KERN_KEYS:
        mine = [row[:10] for row in KERN[k][:10]]
        ref = printed[k]
        for i in range(10):
            for j in range(10):
                if mine[i][j] != ref[i][j]:
                    bad.append((k, i + 1, j + 1, str(mine[i][j]),
                                str(ref[i][j])))
    return bad


# ::Chapter:: 三、常数多项式 CPoly＋κ 乘子＋b^{[m]}＋[t0] acb 残差核对

# CPoly：{生成元幂次 (log2^a, iπ^b, ζ2^c, ζ3^d): Fraction}；零项剔除。
def cp_zero():
    return {}


def cp_const(f):
    return {(0, 0, 0, 0): Fraction(f)} if f != 0 else {}


def cp_canon(a):
    """幺归一：(iπ)²＝−π²＝−6ζ₂，把 b≥2 的 iπ 幂折进 ζ₂ 幂。"""
    out = {}
    for (a_, b_, c_, e_), v in a.items():
        while b_ >= 2:
            b_ -= 2
            c_ += 1
            v = v * (-6)
        if v:
            k = (a_, b_, c_, e_)
            out[k] = out.get(k, Fraction(0)) + v
    return {k: v for k, v in out.items() if v}


def cp_add(a, b):
    return cp_canon(_cp_add_raw(a, b))


def _cp_add_raw(a, b):
    out = dict(a)
    for k, v in b.items():
        s = out.get(k, Fraction(0)) + v
        if s:
            out[k] = s
        else:
            out.pop(k, None)
    return out


def cp_scale(f, a):
    if f == 0:
        return {}
    return {k: v * f for k, v in a.items()}


def cp_mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = (ka[0] + kb[0], ka[1] + kb[1], ka[2] + kb[2], ka[3] + kb[3])
            s = out.get(k, Fraction(0)) + va * vb
            if s:
                out[k] = s
            else:
                out.pop(k, None)
    return cp_canon(out)


def cp_is_zero(a):
    return not a


# 常数原子（CPoly）。
LOG2 = {(1, 0, 0, 0): Fraction(1)}
IPI = {(0, 1, 0, 0): Fraction(1)}       # iπ
ZETA2 = {(0, 0, 1, 0): Fraction(1)}
ZETA3 = {(0, 0, 0, 1): Fraction(1)}
PI2 = {(0, 0, 1, 0): Fraction(6)}       # π²=6ζ₂


def _L(with_log2, sign):
    """κ 的 L：−iπδ−2log2（log2 型）或 −iπδ+2log2（κ3/κ10 型）。"""
    return cp_add(cp_scale(-DELTA, IPI), cp_scale(sign * 2, LOG2))


# κ 表（论文 3674–3692）：{A: (p, A(CPoly), L(CPoly), C2, C3 Fraction)}。
def _kappa_tab():
    d = DELTA
    Lm = _L(True, -1)
    Lp = _L(True, +1)
    return {
        1: (-2, cp_const(2), Lm, 4*d*d + 1, 8*d**3 + 13),
        2: (-2, cp_const(2), Lm, 4*d*d - 7, 8*d**3 + 49),
        3: (0, cp_scale(-1, PI2), Lp, 4*d*d + 5, 8*d**3 + 1),
        4: (-2, cp_const(-2), Lm, 2*d*d + 1, 2*d**3 + 13),
        5: (-2, cp_const(d*d / ((d + 1)*(d + 2))), cp_scale(-d, IPI),
            4*d*d + 12*d + 13, 8*d**3 + 18*d*d + 12*d + 7),
        6: (-2, cp_const(4 / (d + 2)), cp_scale(-d, IPI),
            2*d*d + 4*d + 5, 2*d**3 + 6*d*d + 12*d + 7),
        7: None, 8: None,
        9: (-2, cp_const(2), Lm, 2*d*d - 7, 2*d**3 + 49),
        10: (0, cp_scale(-1, PI2), Lp, 2*d*d + 5, 2*d**3 + 1)}


_KAPPA = _kappa_tab()


def kappa_coeff(A, m):
    """κ_A^{[m]}（ε^m 系数，CPoly）。p 行声称 m=p..p+3；p=0 行仅 m=0,1。"""
    if _KAPPA[A] is None:
        return cp_zero()
    p, aC, Lc, C2, C3 = _KAPPA[A]
    j = m - p
    if j < 0 or j > 3 or (p == 0 and j > 1):
        return None
    if j == 0:
        mult = cp_const(1)
    elif j == 1:
        mult = Lc
    elif j == 2:
        mult = cp_scale(Fraction(1, 2), cp_add(cp_mul(Lc, Lc),
                                               cp_scale(C2, ZETA2)))
    else:
        mult = cp_scale(Fraction(1, 6),
                        cp_add(cp_mul(cp_mul(Lc, Lc), Lc),
                               cp_add(cp_scale(3 * C2, cp_mul(Lc, ZETA2)),
                                      cp_scale(-2 * C3, ZETA3))))
    return cp_mul(aC, mult)


def bvec_cpoly(Wn):
    """17 维 f 帧边界 {m: [CPoly×17]}：u 块＝W·κ（论文 1852–1856），
    v 块＝H1（取 u 块 4..10）。"""
    bs = {}
    for m in (-2, -1, 0, 1):
        kv = [kappa_coeff(A, m) for A in range(1, 11)]
        bu = []
        for i in range(10):
            s = cp_zero()
            for A in range(10):
                if Wn[i][A] != 0 and not cp_is_zero(kv[A]):
                    s = cp_add(s, cp_scale(Wn[i][A], kv[A]))
            bu.append(s)
        bs[m] = bu + list(bu[3:10])
    return bs


def _frac_acb(f, prec=None):
    """Fraction → acb（分子/分母整数精确构造；Fraction 不能直接乘 acb）。"""
    a = acb(f.numerator) / acb(f.denominator)
    return a


def cp_to_acb(cp, prec):
    """CPoly → acb（log2、iπ、ζ2=π²/6、ζ3=acb zeta）。"""
    if not cp:
        return acb(0)
    old = ctx.prec
    ctx.prec = prec
    try:
        pi_c = acb(arb.pi())
        l2 = acb(arb.log2()) if hasattr(arb, "log2") else acb(2).log()
        ipi = acb(0, 1)*pi_c
        z2 = pi_c*pi_c/6
        z3 = acb(3).zeta()
        acc = acb(0)
        for (a, b, c, e), v in cp.items():
            term = (l2**a)*(ipi**b)*(z2**c)*(z3**e)*_frac_acb(v)
            acc = acc + term
        return acc
    finally:
        ctx.prec = old


def _mag(x):
    """acb → float 量级（str 解析 abs_upper；仅供 [t0] 判定与报告）。"""
    a = x.abs_upper()
    s = str(a).replace("[", "").replace("]", "")
    return float(s.split("+/-")[0].strip())


def check_t0(prec=240):
    """[t0] 乘子 vs kappa_acb 闭式：ε=10⁻²/10⁻³ 残差按 ε² 衰减（次项）。"""
    bad = []
    for A in range(1, 11):
        if _KAPPA[A] is None:
            continue
        p = _KAPPA[A][0]
        claimed = [m for m in (-2, -1, 0, 1) if m >= p]
        mags = {}
        for ev in (Fraction(1, 100), Fraction(1, 1000)):
            knum = b04.kappa_acb(A, ev, 7, prec)
            kser = acb(0)
            for m in claimed:
                kser = kser + cp_to_acb(kappa_coeff(A, m), prec) \
                    * _frac_acb(ev**m)
            mags[ev] = _mag(knum - kser)
        r1, r2 = mags[Fraction(1, 100)], mags[Fraction(1, 1000)]
        if not (r2 < r1 / 50 and r1 < 1e2):
            bad.append("κ%d 残差未按 ε² 衰减: %.3e → %.3e" % (A, r1, r2))
    return bad


# ::Chapter:: 四、PairExpr 表达式层（shuffle 归一）＋词和引擎

def _shuffles(a, b):
    """两词全体保序交织（按位置计，重复序列保留——对应 shuffle 乘法）。"""
    if not a:
        return [tuple(b)]
    if not b:
        return [tuple(a)]
    return ([(a[0],) + s for s in _shuffles(a[1:], b)]
            + [(b[0],) + s for s in _shuffles(a, b[1:])])


def pe_const(c):
    """常数 CPoly → PairExpr。"""
    return {((), ()): c} if not cp_is_zero(c) else {}


def pe_c(f):
    return pe_const(cp_const(f))


def pe_clean(pe):
    return {k: v for k, v in pe.items() if not cp_is_zero(v)}


def pe_add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = cp_add(out.get(k, cp_zero()), v)
    return pe_clean(out)


def pe_neg(a):
    return {k: {m: -v for m, v in c.items()} for k, c in a.items()}


def pe_scale(c, a):
    """c: Fraction/int 或 CPoly。"""
    return pe_clean({k: (cp_scale(c, v) if isinstance(c, (Fraction, int))
                         else cp_mul(c, v)) for k, v in a.items()})


def pe_mul(a, b):
    """PairExpr 乘法：同变量 G 词按 shuffle 归一，跨变量成对，常数相乘。"""
    out = {}
    for (uw1, vw1), c1 in a.items():
        for (uw2, vw2), c2 in b.items():
            cc = cp_mul(c1, c2)
            if cp_is_zero(cc):
                continue
            if uw1 and uw2:
                us = _shuffles(uw1, uw2)
            else:
                us = [uw1 or uw2]
            if vw1 and vw2:
                vs = _shuffles(vw1, vw2)
            else:
                vs = [vw1 or vw2]
            for u in us:
                for v in vs:
                    k = (u, v)
                    out[k] = cp_add(out.get(k, cp_zero()), cc)
    return pe_clean(out)


def pe_pow(a, n):
    r = pe_const(cp_const(1))
    for _ in range(n):
        r = pe_mul(r, a)
    return r


def _sum_pe(terms):
    """平铺求和（pe_add 结合，展开成列表避免深嵌套括号）。"""
    acc = {}
    for t in terms:
        acc = pe_add(acc, t)
    return acc


def Gu(*w):
    """G(w;u)，字母 ∈ {"0","-1","1/v","-1/v"}。"""
    return {(tuple(w), ()): cp_const(1)}


def Gv(*w):
    """G(w;v)，字母 ∈ {"0","1","-1"}。"""
    return {((), tuple(w)): cp_const(1)}


# 常用对数简写（跨变量乘积＝对基元素；同变量乘积 shuffle 归一）。
Lu = Gu("0")            # log u
Lv = Gv("0")            # log v
L1pu = Gu("-1")         # log(1+u)
L1muv = Gu("1/v")       # log(1−uv)
L1puv = Gu("-1/v")      # log(1+uv)
L1mv = Gv("1")          # log(1−v)
L1pv = Gv("-1")         # log(1+v)
LUV = pe_add(pe_add(Lu, Lv), pe_neg(L1pu))    # log(uv/(1+u))
LV1 = pe_add(Lv, pe_neg(L1pv))                # log(v/(1+v))


U_ALPHABET = ["0", "-1", "1/v", "-1/v"]
V_ALPHABET = ["0", "1", "-1"]
U_KER = None   # main 里装配：字母名 → 17×17 核
V_KER = None


def _all_words(alphabet, maxlen):
    out = [()]
    for _ in range(maxlen):
        out = [w + (a,) for w in out for a in alphabet]
        # 上行只造 maxlen 层——需逐层累积：
    words = [()]
    frontier = [()]
    for _ in range(maxlen):
        frontier = [w + (a,) for w in frontier for a in alphabet]
        words.extend(frontier)
    return words


def _mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    kk = len(B)
    out = [[Fraction(0)] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for t in range(kk):
            a = Ai[t]
            if a == 0:
                continue
            Bt = B[t]
            row = out[i]
            for j in range(m):
                b = Bt[j]
                if b:
                    row[j] = row[j] + a * b
    return out


def _mat_vec_cpoly(M, vec):
    out = []
    for i in range(len(M)):
        s = cp_zero()
        for j, cf in enumerate(M[i]):
            if cf != 0 and not cp_is_zero(vec[j]):
                s = cp_add(s, cp_scale(cf, vec[j]))
        out.append(s)
    return out


def word_sum(KERN, bs):
    """词和引擎：{n: {(u-词, v-词): [CPoly×17]}}，n=0..NORD。
    f⁽ⁿ⁾＝Σ_{j+j'≤n} G(w;u)G(w̄;v)·R̃^u_{w₁}···R̃^u_{wⱼ}·R̃^v_{w̄₁}···
    R̃^v_{w̄_{j'}}·b^{[n−2−j−j']}（论文 3644–3655，u 矩阵居左）。"""
    global U_KER, V_KER
    U_KER = {"0": KERN["u"], "-1": KERN["1+u"],
             "1/v": KERN["1-uv"], "-1/v": KERN["1+uv"]}
    V_KER = {"0": KERN["v"], "1": KERN["1-v"], "-1": KERN["1+v"]}
    I17 = [[Fraction(int(i == j)) for j in range(NROW)] for i in range(NROW)]

    def chains(alphabet, ker):
        ch = {(): I17}
        frontier = [()]
        for _ in range(NORD):
            frontier = [w + (a,) for w in frontier for a in alphabet]
            for w in frontier:
                ch[w] = _mat_mul(ker[w[0]], ch[w[1:]])
        return ch

    Uc = chains(U_ALPHABET, U_KER)
    Vc = chains(V_ALPHABET, V_KER)
    WS = {n: {} for n in range(NORD + 1)}
    for n in range(NORD + 1):
        for uw in Uc:
            j = len(uw)
            for vw in Vc:
                jp = len(vw)
                if j + jp > n:
                    continue
                m = n - 2 - j - jp
                if m < -2:
                    continue
                M = _mat_mul(Uc[uw], Vc[vw])
                WS[n][(uw, vw)] = _mat_vec_cpoly(M, bs[m])
    return WS


def component_view(WS, n, i):
    """WS → 分量视图：{(u-词, v-词): CPoly}（第 i+1 分量）。"""
    return pe_clean({k: v[i] for k, v in WS[n].items()})


# ::Chapter:: 五、论文印刷式转录（δ=7）＋精确对表 [t1][t2]

def paper_f1():
    """f⁽¹⁾（论文 1949–1963 行）。返回 {i: PairExpr}（i=0..9）。"""
    d = DELTA
    f = {}
    f[0] = pe_add(pe_add(pe_const(cp_scale(-2 * d, IPI)),
                         pe_const(cp_scale(-4, LOG2))),
                  pe_scale(4 * d, LUV))
    f[1] = f[0]
    f[3] = pe_add(pe_const(cp_add(cp_scale(d, IPI),
                                  cp_scale(2, LOG2))),
                  pe_scale(-2 * d, LV1))
    f[4] = pe_add(pe_const(cp_scale(-d * d / (d + 1), IPI)),
                  pe_scale(2 * d, LUV))
    f[5] = pe_add(pe_const(cp_scale(-d * (d + 2) / (d + 1), IPI)),
                  pe_add(pe_scale(2 * d, LUV), pe_scale(4, LV1)))
    f[8] = pe_add(pe_const(cp_add(cp_scale(-d * (1 - d) / (d + 1), IPI),
                                  cp_scale(-2, LOG2))),
                  pe_scale(-2 * d, LV1))
    for i in (2, 6, 7, 9):
        f[i] = {}
    return f


def paper_f2_f3c():
    """f⁽²⁾ 全十分量＋f⁽³⁾ 接触 1,2,3（论文 3714–3802 行）。
    返回 (f2, f3c)：{i: PairExpr}。"""
    d = DELTA
    L = cp_add(cp_scale(-d, IPI), cp_scale(-2, LOG2))
    L3 = cp_add(cp_scale(-d, IPI), cp_scale(2, LOG2))
    X = pe_add(pe_const(L), pe_scale(2 * d, LUV))
    X3 = pe_add(pe_const(L3), pe_scale(2 * d, LUV))

    f2 = {}
    f2[0] = pe_add(pe_mul(X, X),
                   pe_const(cp_scale(1 + 4 * d * d, ZETA2)))
    f2[1] = pe_add(pe_mul(X, X),
                   pe_const(cp_scale(-7 + 4 * d * d, ZETA2)))
    f2[2] = pe_const(cp_scale(-1, PI2))
    f3 = {}
    f3[0] = pe_add(pe_scale(Fraction(1, 3), pe_pow(X, 3)),
                   pe_add(pe_scale(cp_scale(1 + 4 * d * d, ZETA2), X),
                          pe_const(cp_scale(
                              Fraction(-2, 3) * (13 + 8 * d**3), ZETA3))))
    f3[1] = pe_add(pe_scale(Fraction(1, 3), pe_pow(X, 3)),
                   pe_add(pe_scale(cp_scale(-7 + 4 * d * d, ZETA2), X),
                          pe_const(cp_scale(
                              Fraction(-2, 3) * (49 + 8 * d**3), ZETA3))))
    f3[2] = pe_scale(cp_scale(-1, PI2), X3)

    # f⁽²⁾₄（3752–3757）
    f2[3] = pe_add(
        pe_scale(-2 * d * (d + 1), Gv("-1", "-1")),
        pe_add(pe_scale(2 * d * (2 * d + 1), Gv("-1", "0")),
               pe_add(pe_scale(2 * d * d,
                               pe_add(pe_neg(Gu("0", "-1")),
                                      pe_add(Gu("0", "0"),
                                             pe_add(Gu("1/v", "-1"),
                                                    pe_neg(Gu("1/v", "0")))))),
                      pe_add(pe_scale(4 * d * d,
                                      pe_add(Gv("0", "-1"),
                                             pe_neg(Gv("0", "0")))),
                             pe_add(pe_scale(2 * d,
                                             pe_add(Gv("1", "-1"),
                                                    pe_neg(Gv("1", "0")))),
                                    pe_scale(Fraction(1, 12),
                                             _f2_4_bracket(d)))))))

    # f⁽²⁾₅（3761–3765）
    f2[4] = pe_add(
        pe_add(pe_scale(4 * d * d, pe_add(Gu("-1", "-1"),
                                          pe_neg(Gu("-1", "0")))),
               pe_add(pe_scale(4 * d * (d + 1),
                               pe_add(pe_neg(Gu("0", "-1")),
                                      pe_add(Gu("0", "0"), Gv("0", "0")))),
                      pe_scale(4 * d, pe_add(Gu("1/v", "-1"),
                                             pe_neg(Gu("1/v", "0")))))),
        pe_scale(Fraction(1, 12 * (d + 1)), _f2_5_bracket(d)))

    # f⁽²⁾₆（3769–3777）
    f2[5] = _sum_pe([
        pe_scale(4 * d * d, pe_add(Gu("-1", "-1"),
                                   pe_add(pe_neg(Gu("-1", "0")),
                                          pe_add(pe_neg(Gu("0", "-1")),
                                                 Gu("0", "0"))))),
        pe_scale(4 * (d + 1), Gv("-1", "-1")),
        pe_scale(-4 * (2 * d + 1), Gv("-1", "0")),
        pe_scale(-8 * (d + 1), Gv("0", "-1")),
        pe_scale(4 * (d + 1) * (d + 2), Gv("0", "0")),
        pe_scale(4, pe_add(Gv("1", "-1"), pe_neg(Gv("1", "0")))),
        pe_scale(Fraction(1, 12 * (d + 1)), _f2_6_bracket(d))])

    # f⁽²⁾₇＝0
    f2[6] = {}

    # f⁽²⁾₈（3785–3787）
    f2[7] = pe_add(pe_scale(2, pe_add(pe_neg(Gv("-1", "-1")),
                                      pe_add(Gv("-1", "0"),
                                             pe_add(Gv("1", "-1"),
                                                    pe_neg(Gv("1", "0")))))),
                   pe_scale(-2, pe_mul(pe_const(LOG2),
                                       pe_add(L1mv, pe_neg(L1pv)))))

    # f⁽²⁾₉（3790–3797）
    f2[8] = _sum_pe([
        pe_scale(-2 * d * (d + 2), Gv("-1", "-1")),
        pe_scale(4 * d * (d + 1), Gv("-1", "0")),
        pe_scale(2 * d * d, pe_add(pe_neg(Gu("0", "-1")),
                                   pe_add(Gu("0", "0"),
                                          pe_add(Gu("1/v", "-1"),
                                                 pe_neg(Gu("1/v", "0")))))),
        pe_scale(4 * d * (d + 2), pe_add(Gv("0", "-1"), pe_neg(Gv("0", "0")))),
        pe_scale(4 * d, pe_add(Gv("1", "0"), pe_neg(Gv("1", "-1")))),
        pe_scale(Fraction(1, 12 * (d + 1)), _f2_9_bracket(d))])

    # f⁽²⁾₁₀＝−π²/2
    f2[9] = pe_const(cp_scale(Fraction(-1, 2), PI2))
    return f2, f3


def paper_f3_gpl(pf1, pf2, bs):
    """f⁽³⁾ GPL 分量 4..10（论文 3822–3979 行）。相位提取前缀：
    f₄,₅,₆,₉＝−iπδf⁽²⁾+π²δ²/2·f⁽¹⁾+iπ³δ³/6·f⁽⁰⁾；f₇＝无；f₈,₁₀＝仅
    −iπδf⁽²⁾（其余前缀项因 κ 或分量为零而不出现）。f⁽⁰⁾＝b^{[−2]}（04
    步已对论文印刷件核验）。"""
    d = DELTA
    NI = cp_scale(-d, IPI)
    P2 = cp_scale(d * d / 2, PI2)
    I3 = cp_scale(d ** 3 / 6, cp_mul(IPI, PI2))

    def trio(i, with_f1=True, with_f0=True):
        t = pe_mul(pe_const(NI), pf2[i])
        if with_f1:
            t = pe_add(t, pe_scale(P2, pf1[i]))
        if with_f0:
            t = pe_add(t, pe_scale(I3, pe_const(bs[-2][i])))
        return t

    f3 = {}

    # f⁽³⁾₄（3823–3850）
    f3[3] = _sum_pe([
        trio(3),
        pe_scale(2 * d * (d + 1) ** 2, Gv("-1", "-1", "-1")),
        pe_scale(-2 * d * (d + 1) * (2 * d + 1), Gv("-1", "-1", "0")),
        pe_scale(-2 * d * (2 * d * d + 3 * d + 2), Gv("-1", "0", "-1")),
        pe_scale(4 * d * (2 * d * d + 2 * d + 1), Gv("-1", "0", "0")),
        pe_scale(2 * d, pe_add(Gv("-1", "1", "-1"), pe_neg(Gv("-1", "1", "0")))),
        pe_scale(4 * d ** 3, pe_add(Gu("0", "-1", "-1"),
                                    pe_add(pe_neg(Gu("0", "-1", "0")),
                                           pe_add(pe_neg(Gu("1/v", "-1", "-1")),
                                                  Gu("1/v", "-1", "0"))))),
        pe_scale(-4 * d * d * (d + 1), Gv("0", "-1", "-1")),
        pe_scale(4 * d * d * (2 * d + 1), Gv("0", "-1", "0")),
        pe_scale(6 * d ** 3, pe_add(Gu("0", "0", "0"), pe_neg(Gu("0", "0", "-1")))),
        pe_scale(8 * d ** 3, pe_add(Gv("0", "0", "-1"), pe_neg(Gv("0", "0", "0")))),
        pe_scale(4 * d * d, pe_add(Gv("0", "1", "-1"), pe_neg(Gv("0", "1", "0")))),
        pe_scale(2 * d ** 3, pe_add(Gu("0", "1/v", "-1"), pe_neg(Gu("0", "1/v", "0")))),
        pe_scale(2 * d * (d + 1), pe_add(pe_neg(Gv("1", "-1", "-1")),
                                         pe_add(pe_neg(Gv("1", "1", "-1")),
                                                Gv("1", "1", "0")))),
        pe_scale(2 * d * (2 * d + 1), Gv("1", "-1", "0")),
        pe_scale(2 * d * (3 * d + 2), Gv("1", "0", "-1")),
        pe_scale(-4 * d * (2 * d + 1), Gv("1", "0", "0")),
        pe_scale(2 * d * d, pe_add(pe_neg(Gu("-1/v", "0", "-1")),
                                   pe_add(Gu("-1/v", "0", "0"),
                                          pe_add(Gu("-1/v", "1/v", "-1"),
                                                 pe_neg(Gu("-1/v", "1/v", "0")))))),
        pe_scale(2 * d * d * (3 * d + 1),
                 pe_add(Gu("1/v", "0", "-1"), pe_neg(Gu("1/v", "0", "0")))),
        pe_scale(2 * d * d * (d + 1),
                 pe_add(Gu("1/v", "1/v", "0"), pe_neg(Gu("1/v", "1/v", "-1")))),
        pe_scale(-2 * d, pe_mul(Gv("-1", "1"), pe_const(LOG2))),
        pe_scale(8 * d * d, pe_mul(Gv("0", "0"), pe_const(LOG2))),
        pe_scale(-4 * d * d, pe_mul(Gv("0", "1"), pe_const(LOG2))),
        pe_scale(2 * d * (d + 1), pe_mul(Gv("1", "1"), pe_const(LOG2))),
        pe_scale(2 * d * d, pe_mul(Gu("-1/v", "0"), pe_add(Lv, pe_const(LOG2)))),
        pe_scale(-4 * d * d, pe_mul(Gu("0", "-1"),
                                    pe_add(pe_scale(d, Lv), pe_const(cp_scale(-1, LOG2))))),
        pe_scale(d * d, pe_mul(Gu("1/v", "0"),
                               pe_add(pe_scale(d, pe_add(pe_scale(-4, Lv),
                                                         pe_scale(-2, L1pv))),
                                      pe_add(pe_scale(-2, Lv),
                                             pe_const(cp_scale(2, LOG2)))))),
        pe_scale(-2 * d * d, pe_mul(Gu("-1/v", "-1"),
                                    pe_add(pe_add(Lv, pe_neg(L1pv)),
                                           pe_const(LOG2)))),
        pe_scale(2 * d * d, pe_mul(Gu("1/v", "-1"),
                                   pe_add(pe_add(pe_scale(2 * d, Lv), Lv),
                                          pe_add(pe_neg(L1pv),
                                                 pe_const(cp_scale(-1, LOG2)))))),
        pe_scale(-2 * d ** 3, pe_mul(Gu("0", "1/v"), L1pv)),
        pe_scale(-2 * d * d, pe_mul(Gu("-1/v", "1/v"), L1pv)),
        pe_scale(2 * d * d * (d + 1), pe_mul(Gu("1/v", "1/v"), L1pv)),
        pe_scale(d * d, pe_mul(Gu("0", "0"),
                               pe_add(pe_scale(d, pe_add(pe_scale(4, Lv),
                                                         pe_scale(2, L1pv))),
                                      pe_const(cp_scale(-4, LOG2))))),
        pe_scale(d * d, pe_mul(Gv("-1", "0"),
                               pe_add(pe_scale(d, pe_add(pe_scale(4, Lu),
                                                         pe_scale(-4, L1muv))),
                                      pe_add(pe_scale(-2, L1muv),
                                             pe_add(pe_scale(2, Lu),
                                                    pe_const(cp_scale(-4, LOG2))))))),
        pe_scale(2 * d * (d + 1), pe_mul(Gv("-1", "-1"),
                                         pe_add(pe_scale(d, pe_add(L1muv, pe_neg(Lu))),
                                                pe_const(LOG2)))),
        pe_scale(d, pe_mul(Gv("1", "-1"),
                           pe_add(pe_scale(d, pe_add(pe_scale(2, Lu),
                                                     pe_scale(-2, L1puv))),
                                  pe_const(cp_scale(-2, LOG2))))),
        pe_scale(-2 * d * d, pe_mul(Gv("1", "0"),
                                    pe_add(pe_add(pe_neg(L1puv), Lu),
                                           pe_const(cp_scale(2, LOG2))))),
        pe_scale(d * d, pe_mul(Gv("0", "-1"),
                               pe_add(pe_scale(d, pe_add(pe_scale(4, Lu),
                                                         pe_scale(-4, L1muv))),
                                      pe_add(pe_scale(-2, L1muv),
                                             pe_add(pe_scale(2, L1puv),
                                                    pe_const(cp_scale(-4, LOG2))))))),
        pe_scale(Fraction(1, 6), _f3_4_const(d))])

    # f⁽³⁾₅（3854–3880）
    f3[4] = _sum_pe([
        trio(4),
        pe_scale(8 * d ** 3, pe_add(Gu("-1", "-1", "0"), pe_neg(Gu("-1", "-1", "-1")))),
        pe_scale(4 * d * d * (2 * d + 1),
                 pe_add(Gu("-1", "0", "-1"), pe_neg(Gu("-1", "0", "0")))),
        pe_scale(4 * d * d, pe_add(Gu("-1", "1/v", "0"), pe_neg(Gu("-1", "1/v", "-1")))),
        pe_scale(8 * d * d * (d + 1),
                 pe_add(Gu("0", "-1", "-1"), pe_neg(Gu("0", "-1", "0")))),
        pe_scale(8 * d * (d + 1) ** 2,
                 pe_add(pe_neg(Gu("0", "0", "-1")),
                        pe_add(Gu("0", "0", "0"), Gv("0", "0", "0")))),
        pe_scale(8 * d * (d + 1), pe_add(Gu("0", "1/v", "-1"), pe_neg(Gu("0", "1/v", "0")))),
        pe_scale(4 * d, pe_add(Gu("-1/v", "0", "-1"),
                               pe_add(pe_neg(Gu("-1/v", "0", "0")),
                                      pe_add(pe_neg(Gu("-1/v", "1/v", "-1")),
                                             Gu("-1/v", "1/v", "0"))))),
        pe_scale(8 * d * d, pe_add(Gu("1/v", "-1", "0"), pe_neg(Gu("1/v", "-1", "-1")))),
        pe_scale(4 * d * (3 * d + 1),
                 pe_add(Gu("1/v", "0", "-1"), pe_neg(Gu("1/v", "0", "0")))),
        pe_scale(4 * d * (d + 1),
                 pe_add(Gu("1/v", "1/v", "0"), pe_neg(Gu("1/v", "1/v", "-1")))),
        pe_scale(8 * d * (d + 1) ** 2, pe_mul(Gu("0", "0"), Lv)),
        pe_scale(-4 * d, pe_mul(Gu("-1/v", "0"), pe_add(Lv, pe_const(LOG2)))),
        pe_scale(8 * d * (d + 1) ** 2, pe_mul(Gv("0", "0"),
                                              pe_add(LUV, pe_neg(Lv)))),
        pe_scale(d, pe_mul(Gu("1/v", "0"),
                           pe_add(pe_scale(d, pe_add(pe_scale(-8, Lv),
                                                     pe_scale(-4, L1pv))),
                                  pe_add(pe_scale(-4, Lv),
                                         pe_const(cp_scale(4, LOG2)))))),
        pe_scale(4 * d, pe_mul(Gu("-1/v", "-1"),
                               pe_add(pe_add(Lv, pe_neg(L1pv)), pe_const(LOG2)))),
        pe_scale(8 * d * d, pe_mul(Gu("-1", "-1"),
                                   pe_add(pe_scale(d, Lv),
                                          pe_add(Lv, pe_neg(L1pv))))),
        pe_scale(-8 * d * (d + 1), pe_mul(Gu("0", "-1"),
                                          pe_add(pe_scale(d, Lv),
                                                 pe_add(Lv, pe_neg(L1pv))))),
        pe_scale(4 * d, pe_mul(Gu("1/v", "-1"),
                               pe_add(pe_scale(2 * d, Lv),
                                      pe_add(Lv,
                                             pe_add(pe_neg(L1pv),
                                                    pe_const(cp_scale(-1, LOG2))))))),
        pe_scale(-4 * d * d, pe_mul(Gu("-1", "0"),
                                    pe_add(pe_scale(2 * d, Lv),
                                           pe_add(pe_scale(2, Lv), pe_neg(L1pv))))),
        pe_scale(4 * d * d, pe_mul(Gu("-1", "1/v"), L1pv)),
        pe_scale(-8 * d * (d + 1), pe_mul(Gu("0", "1/v"), L1pv)),
        pe_scale(4 * d, pe_mul(Gu("-1/v", "1/v"), L1pv)),
        pe_scale(4 * d * (d + 1), pe_mul(Gu("1/v", "1/v"), L1pv)),
        pe_scale(4 * d * (d + 1), pe_mul(Gv("-1", "-1"),
                                         pe_add(L1muv, pe_neg(L1pu)))),
        pe_scale(-4 * d * (2 * d + 1), pe_mul(Gv("-1", "0"),
                                              pe_add(L1muv, pe_neg(L1pu)))),
        pe_scale(d, pe_mul(Gv("0", "-1"),
                           pe_add(pe_scale(d, pe_add(pe_scale(8, L1pu),
                                                     pe_scale(-8, L1muv))),
                                  pe_add(pe_add(pe_scale(-4, L1muv),
                                                pe_scale(-4, L1puv)),
                                         pe_scale(8, L1pu))))),
        pe_scale(-4 * d, pe_mul(Gv("1", "-1"), pe_add(L1pu, pe_neg(L1puv)))),
        pe_scale(4 * d, pe_mul(Gv("1", "0"), pe_add(L1pu, pe_neg(L1puv)))),
        pe_scale(Fraction(1, 6 * (d + 1)), _f3_5_const(d))])

    # f⁽³⁾₆（3884–3911）
    f3[5] = _sum_pe([
        trio(5),
        pe_scale(8 * d ** 3, pe_add(pe_neg(Gu("-1", "-1", "-1")),
                                    pe_add(Gu("-1", "-1", "0"),
                                           pe_add(Gu("0", "-1", "-1"),
                                                  pe_neg(Gu("0", "-1", "0")))))),
        pe_scale(-4 * (d + 1) ** 2, Gv("-1", "-1", "-1")),
        pe_scale(4 * (d + 1) * (2 * d + 1), Gv("-1", "-1", "0")),
        pe_scale(4 * d * d * (2 * d + 1),
                 pe_add(Gu("-1", "0", "-1"),
                        pe_add(pe_neg(Gu("-1", "0", "0")),
                               pe_add(pe_neg(Gu("0", "0", "-1")),
                                      Gu("0", "0", "0"))))),
        pe_scale(4 * (2 * d * d + 3 * d + 2), Gv("-1", "0", "-1")),
        pe_scale(-8 * (2 * d * d + 2 * d + 1), Gv("-1", "0", "0")),
        pe_scale(4, pe_add(Gv("-1", "1", "0"), pe_neg(Gv("-1", "1", "-1")))),
        pe_scale(4 * d * d, pe_add(pe_neg(Gu("-1", "1/v", "-1")),
                                   pe_add(Gu("-1", "1/v", "0"),
                                          pe_add(Gu("0", "1/v", "-1"),
                                                 pe_neg(Gu("0", "1/v", "0")))))),
        pe_scale(8 * (d + 1) ** 2, Gv("0", "-1", "-1")),
        pe_scale(-8 * (d + 1) * (2 * d + 1), Gv("0", "-1", "0")),
        pe_scale(-16 * (d + 1) ** 2, Gv("0", "0", "-1")),
        pe_scale(8 * (d + 1) ** 2 * (d + 2), Gv("0", "0", "0")),
        pe_scale(8 * (d + 1), pe_add(Gv("0", "1", "-1"), pe_neg(Gv("0", "1", "0")))),
        pe_scale(4 * (d + 1), pe_add(pe_neg(Gv("1", "-1", "-1")),
                                     pe_add(pe_neg(Gv("1", "1", "-1")),
                                            Gv("1", "1", "0")))),
        pe_scale(4 * (2 * d + 1), Gv("1", "-1", "0")),
        pe_scale(4 * (3 * d + 2), Gv("1", "0", "-1")),
        pe_scale(-8 * (2 * d + 1), Gv("1", "0", "0")),
        pe_scale(4, pe_mul(Gv("-1", "1"), pe_const(LOG2))),
        pe_scale(-8 * (d + 1), pe_mul(Gv("0", "1"), pe_const(LOG2))),
        pe_scale(4 * (d + 1), pe_mul(Gv("1", "1"), pe_const(LOG2))),
        pe_mul(Gv("1", "-1"), pe_add(pe_scale(d, pe_add(pe_scale(4, Lu),
                                                        pe_scale(-4, L1pu))),
                                     pe_const(cp_scale(-4, LOG2)))),
        pe_scale(-4 * d, pe_mul(Gv("1", "0"),
                                pe_add(pe_add(Lu, pe_neg(L1pu)),
                                       pe_const(cp_scale(2, LOG2))))),
        pe_scale(-8 * d * (d + 1) ** 2, pe_mul(Gv("0", "0"),
                                               pe_add(L1pu, pe_neg(Lu)))),
        pe_scale(-4 * (d + 1), pe_mul(Gv("-1", "-1"),
                                      pe_add(pe_scale(d, pe_add(pe_neg(Lu), L1pu)),
                                             pe_const(LOG2)))),
        pe_scale(8 * (d + 1), pe_mul(Gv("0", "-1"),
                                     pe_add(pe_scale(d, pe_add(pe_neg(Lu), L1pu)),
                                            pe_const(LOG2)))),
        pe_scale(d, pe_mul(Gv("-1", "0"),
                           pe_add(pe_scale(d, pe_add(pe_scale(8, L1pu),
                                                     pe_scale(-8, Lu))),
                                  pe_add(pe_scale(-4, Lu),
                                         pe_add(pe_scale(4, L1pu),
                                                pe_const(cp_scale(8, LOG2))))))),
        pe_scale(8 * d * d, pe_mul(Gu("-1", "-1"),
                                   pe_add(pe_scale(d, Lv),
                                          pe_add(Lv, pe_neg(L1pv))))),
        pe_scale(-8 * d * d, pe_mul(Gu("0", "-1"),
                                    pe_add(pe_scale(d, Lv),
                                           pe_add(Lv, pe_neg(L1pv))))),
        pe_scale(-4 * d * d, pe_mul(Gu("-1", "0"),
                                    pe_add(pe_scale(2 * d, Lv),
                                           pe_add(pe_scale(2, Lv), pe_neg(L1pv))))),
        pe_scale(4 * d * d, pe_mul(Gu("0", "0"),
                                   pe_add(pe_scale(2 * d, Lv),
                                          pe_add(pe_scale(2, Lv), pe_neg(L1pv))))),
        pe_scale(4 * d * d, pe_mul(Gu("-1", "1/v"), L1pv)),
        pe_scale(-4 * d * d, pe_mul(Gu("0", "1/v"), L1pv)),
        pe_scale(Fraction(1, 6 * (d + 1)), _f3_6_const(d))])

    # f⁽³⁾₇（3915–3925，无前缀）
    lpu_lmv = pe_mul(L1pu, L1mv)          # log(1+u)·log(1−v)
    lmv_lpuv = pe_mul(L1mv, L1puv)        # log(1−v)·log(1+uv)
    lpu_lpv = pe_mul(L1pu, L1pv)          # log(1+u)·log(1+v)
    lpv_lmuv = pe_mul(L1pv, L1muv)        # log(1+v)·log(1−uv)
    f3[6] = _sum_pe([
        pe_scale(2 * d, _sum_pe([
            pe_neg(Gu("-1/v", "0", "-1")), Gu("-1/v", "0", "0"),
            Gu("-1/v", "1/v", "-1"), pe_neg(Gu("-1/v", "1/v", "0")),
            Gu("1/v", "0", "-1"), pe_neg(Gu("1/v", "0", "0")),
            pe_neg(Gu("1/v", "1/v", "-1")), Gu("1/v", "1/v", "0")])),
        pe_scale(2 * d, pe_mul(Gu("-1/v", "0"), pe_add(Lv, pe_const(LOG2)))),
        pe_scale(-2 * d, pe_mul(Gu("1/v", "0"), pe_add(Lv, pe_const(LOG2)))),
        pe_scale(-2 * d, pe_mul(Gu("-1/v", "-1"),
                                pe_add(pe_add(Lv, pe_neg(L1pv)), pe_const(LOG2)))),
        pe_scale(2 * d, pe_mul(Gu("1/v", "-1"),
                               pe_add(pe_add(Lv, pe_neg(L1pv)), pe_const(LOG2)))),
        pe_scale(-2 * d, pe_mul(Gu("-1/v", "1/v"), L1pv)),
        pe_scale(2 * d, pe_mul(Gu("1/v", "1/v"), L1pv)),
        pe_scale(2 * d, pe_mul(Gv("-1", "-1"), pe_add(L1muv, pe_neg(L1pu)))),
        pe_scale(-2 * d, pe_mul(Gv("-1", "0"), pe_add(L1muv, pe_neg(L1pu)))),
        pe_scale(2 * d, pe_mul(Gv("1", "-1"), pe_add(L1pu, pe_neg(L1puv)))),
        pe_scale(-2 * d, pe_mul(Gv("1", "0"), pe_add(L1pu, pe_neg(L1puv)))),
        pe_scale(-2 * d, pe_mul(Gv("0", "-1"), pe_add(L1muv, pe_neg(L1puv)))),
        pe_scale(-d, pe_scale(Fraction(1, 3), _sum_pe([
            pe_scale(6, pe_mul(pe_const(LOG2), lpu_lmv)),
            pe_scale(-6, pe_mul(pe_const(LOG2), lmv_lpuv)),
            pe_scale(-6, pe_mul(pe_const(LOG2), lpu_lpv)),
            pe_scale(6, pe_mul(pe_const(LOG2), lpv_lmuv)),
            pe_mul(pe_const(PI2), L1muv),
            pe_mul(pe_const(cp_scale(-1, PI2)), L1puv)])))])

    # f⁽³⁾₈（3929–3939，前缀仅 −iπδf⁽²⁾）
    f3[7] = _sum_pe([
        pe_mul(pe_const(NI), pf2[7]),
        pe_scale(2 * (2 * d + 3), Gv("-1", "-1", "-1")),
        pe_scale(-6 * (d + 1), Gv("-1", "-1", "0")),
        pe_scale(2 * (3 * d + 2),
                 pe_add(Gv("1", "0", "-1"), pe_neg(Gv("-1", "0", "-1")))),
        pe_scale(4 * (2 * d + 1),
                 pe_add(Gv("-1", "0", "0"), pe_neg(Gv("1", "0", "0")))),
        pe_scale(2, pe_add(Gv("-1", "1", "0"), pe_neg(Gv("-1", "1", "-1")))),
        pe_scale(4 * (d + 2), pe_add(pe_neg(Gv("0", "-1", "-1")),
                                     pe_add(Gv("0", "-1", "0"),
                                            pe_add(Gv("0", "1", "-1"),
                                                   pe_neg(Gv("0", "1", "0")))))),
        pe_scale(-2 * (d - 1), Gv("1", "-1", "-1")),
        pe_scale(2 * (2 * d - 1), Gv("1", "-1", "0")),
        pe_scale(2 * (d + 3), pe_add(Gv("1", "1", "0"), pe_neg(Gv("1", "1", "-1")))),
        pe_scale(2, pe_mul(Gv("-1", "1"), pe_const(LOG2))),
        pe_scale(4 * (d + 2), pe_mul(Gv("0", "-1"), pe_const(LOG2))),
        pe_scale(-4 * (d + 2), pe_mul(Gv("0", "1"), pe_const(LOG2))),
        pe_scale(2 * (d + 3), pe_mul(Gv("1", "1"), pe_const(LOG2))),
        pe_mul(Gv("1", "-1"), pe_add(pe_scale(d, pe_add(pe_scale(2, Lu),
                                                        pe_scale(-2, L1pu))),
                                     pe_const(cp_scale(-6, LOG2)))),
        pe_scale(2 * d, pe_mul(Gv("-1", "0"),
                               pe_add(pe_add(Lu, pe_neg(L1pu)),
                                      pe_const(cp_scale(2, LOG2))))),
        pe_scale(-2 * d, pe_mul(Gv("1", "0"),
                                pe_add(pe_add(Lu, pe_neg(L1pu)),
                                       pe_const(cp_scale(2, LOG2))))),
        pe_mul(Gv("-1", "-1"),
               pe_add(pe_scale(d, pe_add(pe_scale(-2, Lu), pe_add(pe_scale(2, L1pu),
                                                                  pe_const(cp_scale(-2, LOG2))))),
                      pe_const(cp_scale(-2, LOG2)))),
        pe_scale(Fraction(1, 3), pe_mul(pe_add(L1mv, pe_neg(L1pv)),
                                         pe_add(pe_mul(pe_const(cp_scale(-6 * d, LOG2)), Lu),
                                                pe_add(pe_mul(pe_const(cp_scale(6 * d, LOG2)), L1pu),
                                                       pe_add(pe_const(cp_add(cp_scale(-d, PI2),
                                                                              cp_scale(-3, PI2))),
                                                              pe_const(cp_mul(cp_scale(6, LOG2),
                                                                              LOG2)))))))])
    # f⁽³⁾₉（3943–3973）
    f3[8] = _sum_pe([
        trio(8),
        pe_scale(2 * d * (d + 2) ** 2, Gv("-1", "-1", "-1")),
        pe_scale(4 * d * (d + 1) * (d + 2),
                 pe_add(pe_neg(Gv("-1", "-1", "0")), pe_neg(Gv("-1", "0", "-1")))),
        pe_scale(8 * d * (d + 1) ** 2, Gv("-1", "0", "0")),
        pe_scale(4 * d ** 3, pe_add(Gu("0", "-1", "-1"),
                                    pe_add(pe_neg(Gu("0", "-1", "0")),
                                           pe_add(pe_neg(Gu("1/v", "-1", "-1")),
                                                  Gu("1/v", "-1", "0"))))),
        pe_scale(-4 * d * (d * d + 4 * d + 2), Gv("0", "-1", "-1")),
        pe_scale(8 * d * (d * d + 3 * d + 1), Gv("0", "-1", "0")),
        pe_scale(2 * d * d * (3 * d + 4),
                 pe_add(Gu("0", "0", "0"), pe_neg(Gu("0", "0", "-1")))),
        pe_scale(8 * d * (d * d + 4 * d + 2),
                 pe_add(Gv("0", "0", "-1"), pe_neg(Gv("0", "0", "0")))),
        pe_scale(8 * d * (d + 1), pe_add(Gv("0", "1", "0"), pe_neg(Gv("0", "1", "-1")))),
        pe_scale(2 * d * d * (d + 4),
                 pe_add(Gu("0", "1/v", "-1"), pe_neg(Gu("0", "1/v", "0")))),
        pe_scale(4 * d * d, pe_add(Gv("1", "-1", "-1"),
                                   pe_add(Gu("-1/v", "0", "-1"),
                                          pe_add(pe_neg(Gu("-1/v", "0", "0")),
                                                 pe_add(pe_neg(Gu("-1/v", "1/v", "-1")),
                                                        Gu("-1/v", "1/v", "0")))))),
        pe_scale(-8 * d * d, Gv("1", "-1", "0")),
        pe_scale(-4 * d * (3 * d + 2), Gv("1", "0", "-1")),
        pe_scale(8 * d * (2 * d + 1), Gv("1", "0", "0")),
        pe_scale(4 * d * (d + 2), pe_add(Gv("1", "1", "-1"), pe_neg(Gv("1", "1", "0")))),
        pe_scale(2 * d * d * (3 * d + 2),
                 pe_add(Gu("1/v", "0", "-1"), pe_neg(Gu("1/v", "0", "0")))),
        pe_scale(2 * d * d * (d + 2),
                 pe_add(Gu("1/v", "1/v", "0"), pe_neg(Gu("1/v", "1/v", "-1")))),
        pe_scale(-8 * d * d, pe_mul(Gv("0", "0"), pe_const(LOG2))),
        pe_scale(8 * d * (d + 1), pe_mul(Gv("0", "1"), pe_const(LOG2))),
        pe_scale(-4 * d * (d + 2), pe_mul(Gv("1", "1"), pe_const(LOG2))),
        pe_scale(-4 * d * d, pe_mul(Gu("-1/v", "0"), pe_add(Lv, pe_const(LOG2)))),
        pe_scale(d * d, pe_mul(Gu("1/v", "0"),
                               pe_add(pe_scale(d, pe_add(pe_scale(-4, Lv),
                                                         pe_scale(-2, L1pv))),
                                      pe_scale(-4, Lv)))),
        pe_scale(-4 * d * d, pe_mul(Gu("0", "-1"),
                                    pe_add(pe_scale(d, Lv),
                                           pe_add(pe_scale(2, Lv),
                                                  pe_add(pe_scale(-2, L1pv),
                                                         pe_const(LOG2)))))),
        pe_scale(4 * d * d, pe_mul(Gu("-1/v", "-1"),
                                   pe_add(pe_add(Lv, pe_neg(L1pv)), pe_const(LOG2)))),
        pe_scale(4 * d * d, pe_mul(Gu("1/v", "-1"),
                                   pe_add(pe_scale(d, Lv),
                                          pe_add(Lv, pe_neg(L1pv))))),
        pe_scale(-2 * d * d * (d + 4), pe_mul(Gu("0", "1/v"), L1pv)),
        pe_scale(4 * d * d, pe_mul(Gu("-1/v", "1/v"), L1pv)),
        pe_scale(2 * d * d * (d + 2), pe_mul(Gu("1/v", "1/v"), L1pv)),
        pe_scale(d * d, pe_mul(Gu("0", "0"),
                               pe_add(pe_add(pe_scale(d, pe_add(pe_scale(4, Lv),
                                                                 pe_scale(2, L1pv))),
                                             pe_scale(8, Lv)),
                                      pe_const(cp_scale(4, LOG2))))),
        pe_scale(2 * d * d * (d + 2), pe_mul(Gv("-1", "-1"),
                                             pe_add(L1muv, pe_neg(Lu)))),
        pe_scale(-4 * d * d * (d + 1), pe_mul(Gv("-1", "0"),
                                              pe_add(L1muv, pe_neg(Lu)))),
        pe_scale(d, pe_mul(Gv("0", "-1"),
                           pe_add(pe_scale(d, pe_add(
                               pe_scale(d, pe_add(pe_scale(4, Lu),
                                                  pe_scale(-4, L1muv))),
                               pe_add(pe_scale(-4, L1muv),
                                      pe_add(pe_scale(-4, L1puv),
                                             pe_scale(8, Lu))))),
                                  pe_const(cp_scale(-8, LOG2))))),
        pe_scale(4 * d * d, pe_mul(Gv("1", "0"),
                                   pe_add(pe_add(pe_neg(L1puv), Lu),
                                          pe_const(cp_scale(2, LOG2))))),
        pe_scale(d, pe_mul(Gv("1", "-1"),
                           pe_add(pe_scale(d, pe_add(pe_scale(4, L1puv),
                                                     pe_scale(-4, Lu))),
                                  pe_const(cp_scale(8, LOG2))))),
        pe_scale(Fraction(1, 6 * (d + 1)), _f3_9_const(d))])

    # f⁽³⁾₁₀（3977–3978，前缀仅 −iπδf⁽²⁾）
    f3[9] = _sum_pe([
        pe_mul(pe_const(NI), pf2[9]),
        pe_scale(4 * d, pe_add(Gv("0", "-1", "-1"),
                               pe_add(pe_neg(Gv("0", "-1", "0")),
                                      pe_add(pe_neg(Gv("0", "1", "-1")),
                                             Gv("0", "1", "0"))))),
        pe_scale(-4 * d, pe_mul(Gv("0", "-1"), pe_const(LOG2))),
        pe_scale(4 * d, pe_mul(Gv("0", "1"), pe_const(LOG2))),
        pe_mul(pe_const(cp_scale(-1, PI2)),
               pe_add(pe_scale(d, Lv), pe_const(LOG2)))])

    return f3


def _f3_4_const(d):
    """f⁽³⁾₄ 的 (1/6)[...] 常数括号（3846–3850 行）。"""
    A = pe_add(pe_mul(pe_const(cp_scale(-2, PI2)), L1muv),
               pe_add(pe_mul(pe_const(cp_scale(2, PI2)), Lu),
                      pe_add(pe_mul(pe_const(cp_scale(2, PI2)), L1pv),
                             pe_const(cp_scale(-8, ZETA3)))))
    B = pe_add(
        pe_mul(pe_add(pe_mul(pe_const(cp_scale(-12, LOG2)), Lu),
                      pe_const(cp_scale(-2, PI2))), L1mv),
        pe_add(pe_scale(-12, pe_mul(pe_const(LOG2), pe_mul(Lu, L1pv))),
               pe_add(pe_mul(pe_add(pe_mul(pe_const(cp_scale(12, LOG2)), L1pv),
                                    pe_neg(pe_const(cp_scale(2, PI2)))), L1muv),
                      pe_add(pe_mul(pe_add(pe_mul(pe_const(cp_scale(12, LOG2)), L1mv),
                                           pe_const(cp_scale(2, PI2))), L1puv),
                             pe_mul(pe_const(cp_scale(2, PI2)), L1pv)))))
    C = pe_add(
        pe_mul(pe_const(cp_add(cp_mul(cp_scale(12, LOG2), LOG2),
                               cp_scale(-2, PI2))), L1mv),
        pe_add(pe_mul(pe_const(cp_add(cp_scale(-1, PI2),
                                      cp_mul(cp_scale(-24, LOG2), LOG2))), Lv),
             pe_mul(pe_const(cp_add(cp_scale(3, PI2),
                                    cp_mul(cp_scale(12, LOG2), LOG2))), L1pv)))
    D = pe_const(cp_add(cp_scale(26, ZETA3),
                        cp_add(cp_mul(cp_scale(8, LOG2), cp_mul(LOG2, LOG2)),
                               cp_mul(cp_scale(1, PI2), LOG2))))
    return pe_add(pe_scale(d ** 3, A),
                  pe_add(pe_scale(d * d, B), pe_add(pe_scale(d, C), D)))


def _f3_5_const(d):
    """f⁽³⁾₅ 的 (1/(6(δ+1)))[...] 常数括号（3874–3880 行）。"""
    dd24 = 24 * d * (d + 1)
    A = pe_const(cp_scale(-16 * d ** 4 - 36 * d ** 3, ZETA3))
    B = pe_scale(dd24, pe_mul(pe_const(LOG2), pe_mul(L1pv, L1muv)))
    C = pe_mul(pe_add(pe_mul(pe_const(cp_scale(-dd24, LOG2)), L1mv),
                      pe_const(cp_scale(-4 * d * d - 4 * d, PI2))), L1puv)
    D = pe_const(cp_scale(-24 * d * d, ZETA3))
    E = pe_mul(L1pu, pe_add(
        pe_const(cp_add(cp_scale(4 * d ** 3, PI2),
                        cp_scale(12 * d * d + 8 * d, PI2))),
        pe_add(pe_mul(pe_const(cp_scale(dd24, LOG2)), L1mv),
               pe_mul(pe_const(cp_scale(-dd24, LOG2)), L1pv))))
    F = pe_scale(-4 * d ** 3 - 8 * d * d - 4 * d,
                 pe_mul(pe_const(PI2), L1muv))
    G = pe_scale(4 * d ** 4 + 16 * d ** 3 + 25 * d * d + 13 * d,
                 pe_mul(pe_const(PI2), LUV))
    H = pe_const(cp_scale(-14 * d, ZETA3))
    return _sum_pe([A, B, C, D, E, F, G, H])


def _f3_6_const(d):
    """f⁽³⁾₆ 的 (1/(6(δ+1)))[...] 常数括号（3903–3911 行）。"""
    L2 = cp_mul(cp_scale(24 * (d + 1), LOG2), LOG2)     # (24δ+24)log²2
    A = pe_const(cp_scale(-16 * d ** 4 - 20 * d ** 3, ZETA3))
    B = pe_mul(pe_const(cp_add(cp_add(cp_scale(-4 * d * d - 8 * d, PI2), L2),
                               cp_scale(-4, PI2))), L1mv)
    C = pe_const(cp_scale(-48 * d * d, ZETA3))
    D = pe_mul(pe_const(cp_add(
        cp_add(cp_scale(-4 * d ** 3 - 8 * d * d - 10 * d, PI2),
               cp_mul(cp_scale(-24 * (d + 1), LOG2), LOG2)),
        cp_scale(-6, PI2))), L1pv)
    dd24 = 24 * d * (d + 1)
    E = pe_mul(L1pu, pe_add(
        pe_const(cp_add(cp_scale(-4 * d ** 4 - 12 * d ** 3, PI2),
                        cp_scale(-13 * d * d - 5 * d, PI2))),
        pe_add(pe_mul(pe_const(cp_scale(dd24, LOG2)), L1mv),
               pe_mul(pe_const(cp_scale(-dd24, LOG2)), L1pv))))
    F = pe_mul(Lu, pe_add(
        pe_const(cp_add(cp_scale(4 * d ** 4 + 12 * d ** 3, PI2),
                        cp_scale(13 * d * d + 5 * d, PI2))),
        pe_add(pe_mul(pe_const(cp_scale(-dd24, LOG2)), L1mv),
               pe_mul(pe_const(cp_scale(dd24, LOG2)), L1pv))))
    G = pe_scale(4 * d ** 4 + 16 * d ** 3 + 25 * d * d + 23 * d + 10,
                 pe_mul(pe_const(PI2), Lv))
    H = pe_const(cp_scale(-62 * d - 28, ZETA3))
    return _sum_pe([A, B, C, D, E, F, G, H])


def _f3_9_const(d):
    """f⁽³⁾₉ 的 (1/(6(δ+1)))[...] 常数括号（3966–3973 行）。"""
    L2 = cp_mul(LOG2, LOG2)
    A = pe_add(pe_mul(pe_const(cp_scale(-2, PI2)), L1muv),
               pe_add(pe_mul(pe_const(cp_scale(2, PI2)), Lu),
                      pe_add(pe_mul(pe_const(cp_scale(2, PI2)), L1pv),
                             pe_const(cp_scale(-8, ZETA3)))))
    B = pe_add(
        pe_mul(pe_add(pe_mul(pe_const(cp_scale(24, LOG2)), Lu),
                      pe_const(cp_scale(4, PI2))), L1mv),
        pe_add(pe_scale(-6, pe_mul(pe_const(PI2), L1muv)),
               pe_add(pe_mul(pe_add(pe_mul(pe_const(cp_scale(-24, LOG2)), L1mv),
                                    pe_const(cp_scale(-4, PI2))), L1puv),
                      pe_add(pe_scale(10, pe_mul(pe_const(PI2), Lu)),
                             pe_add(pe_scale(6, pe_mul(pe_const(PI2), L1pv)),
                                    pe_const(cp_scale(32, ZETA3)))))))
    C = pe_add(
        pe_mul(pe_add(pe_mul(pe_const(cp_scale(24, LOG2)), Lu),
                      pe_const(cp_add(cp_scale(12, PI2),
                                      cp_mul(cp_scale(-24, LOG2), LOG2)))), L1mv),
        pe_add(pe_scale(-4, pe_mul(pe_const(PI2), L1muv)),
               pe_add(pe_mul(pe_add(pe_mul(pe_const(cp_scale(-24, LOG2)), L1mv),
                                    pe_const(cp_scale(-4, PI2))), L1puv),
                      pe_add(pe_scale(8, pe_mul(pe_const(PI2), Lu)),
                             pe_add(pe_mul(pe_const(cp_add(
                                 cp_mul(cp_scale(24, LOG2), LOG2),
                                 cp_scale(-17, PI2))), Lv),
                                  pe_add(pe_scale(13, pe_mul(pe_const(PI2), L1pv)),
                                         pe_const(cp_scale(48, ZETA3))))))))
    D = pe_add(
        pe_mul(pe_const(cp_add(cp_scale(8, PI2),
                               cp_mul(cp_scale(-24, LOG2), LOG2))), L1mv),
        pe_add(pe_mul(pe_const(cp_add(cp_mul(cp_scale(24, LOG2), LOG2),
                                      cp_scale(-17, PI2))), Lv),
             pe_add(pe_scale(9, pe_mul(pe_const(PI2), L1pv)),
                    pe_const(cp_add(cp_add(cp_scale(-70, ZETA3),
                                           cp_scale(-8, cp_mul(L2, LOG2))),
                                    cp_mul(cp_scale(7, PI2), LOG2))))))
    E = pe_const(cp_add(cp_add(cp_scale(-98, ZETA3),
                               cp_scale(-8, cp_mul(L2, LOG2))),
                        cp_mul(cp_scale(7, PI2), LOG2)))
    return pe_add(pe_scale(d ** 4, A),
                  pe_add(pe_scale(d ** 3, B),
                         pe_add(pe_scale(d * d, C), pe_add(pe_scale(d, D), E))))

def _f2_4_bracket(d):
    """f⁽²⁾₄ 的 (1/12)[...] 括号（3755–3757 行）。"""
    A = pe_add(pe_scale(24, pe_mul(Lu, L1pv)),
               pe_add(pe_scale(-24, pe_mul(L1pv, L1muv)),
                      pe_add(pe_mul(pe_const(cp_scale(24, IPI)), Lv),
                             pe_add(pe_mul(pe_const(cp_scale(-24, IPI)),
                                           L1pv),
                                    pe_const(cp_scale(6, PI2))))))
    B = pe_add(pe_mul(pe_const(cp_scale(-24, LOG2)), L1mv),
               pe_add(pe_mul(pe_const(cp_scale(48, LOG2)), Lv),
                      pe_add(pe_mul(pe_const(cp_scale(-24, LOG2)), L1pv),
                             pe_const(cp_mul(cp_scale(-24, IPI), LOG2)))))
    C = pe_const(cp_add(cp_scale(-1, PI2),
                        cp_mul(cp_scale(-24, LOG2), LOG2)))
    return pe_add(pe_scale(d * d, A), pe_add(pe_scale(d, B), C))


def _f2_5_bracket(d):
    """f⁽²⁾₅ 的 (1/(12(δ+1)))[...] 括号（3763–3765 行）。"""
    part1 = pe_mul(pe_add(pe_scale((d * (48 * d + 96) + 48) * d, Lv),
                          pe_const(cp_mul(cp_scale(-24 * (d + 1), IPI),
                                          cp_const(d * d)))),
                   LUV)
    part2 = pe_scale(d * (48 * d + 48), pe_mul(L1pu, L1pv))
    part3 = pe_scale((-48 * d - 48) * d, pe_mul(L1pv, L1muv))
    part4 = pe_scale(d * ((-48 * d - 96) * d - 48), pe_pow(Lv, 2))
    # δ(δ(12π²−2π²δ)+13π²)＝(12δ²+13δ−2δ³)π²
    part5 = pe_const(cp_scale(12 * d * d + 13 * d - 2 * d**3, PI2))
    return pe_add(part1, pe_add(part2,
                                pe_add(part3, pe_add(part4, part5))))


def _f2_6_bracket(d):
    """f⁽²⁾₆ 的 (1/(12(δ+1)))[...] 括号（3772–3777 行）。"""
    part1 = pe_add(
        pe_add(pe_const(cp_mul(cp_scale(-24 * (d + 1), IPI),
                               cp_const(d * d))),
               pe_scale((d * (48 * d + 96) + 48) * d, Lv)),
        pe_scale((-48 * d - 48) * d, L1pv))
    part1 = pe_mul(part1, LUV)
    part2 = pe_const(cp_scale(d * 13 - 2 * d**3, PI2))
    part3 = pe_mul(pe_const(cp_scale(-48 * d - 48, LOG2)), L1mv)
    part4 = pe_add(pe_mul(pe_const(cp_scale(48 * (d + 1), LOG2)), L1pv),
                   pe_mul(pe_const(cp_scale(48 * d * (d + 1), IPI)), L1pv))
    part5 = pe_mul(Lv, pe_add(
        pe_scale(d * ((-48 * d - 96) * d - 48), Lv),
        pe_add(pe_scale(d * 48 * (d + 1), L1pv),
               pe_const(cp_mul(cp_scale(-48 * (d + 1), IPI),
                               cp_const(d))))))
    part6 = pe_const(cp_scale(10, PI2))
    return pe_add(part1, pe_add(part2, pe_add(
        part3, pe_add(part4, pe_add(part5, part6)))))


def _f2_9_bracket(d):
    """f⁽²⁾₉ 的 (1/(12(δ+1)))[...] 括号（3793–3797 行）。"""
    A = pe_add(pe_scale(24, pe_mul(Lu, L1pv)),
               pe_add(pe_scale(-24, pe_mul(L1pv, L1muv)),
                      pe_add(pe_mul(pe_const(cp_scale(24, IPI)), Lv),
                             pe_add(pe_mul(pe_const(cp_scale(-24, IPI)),
                                           L1pv),
                                    pe_const(cp_scale(6, PI2))))))
    B = pe_add(pe_scale(24, pe_mul(Lu, L1pv)),
               pe_add(pe_scale(-24, pe_mul(L1pv, L1muv)),
                      pe_add(pe_mul(pe_const(cp_scale(48, LOG2)), L1mv),
                             pe_add(pe_mul(pe_const(cp_add(
                                 cp_scale(-48, LOG2),
                                 cp_scale(24, IPI))), Lv),
                                    pe_add(pe_mul(pe_const(
                                        cp_scale(-24, IPI)), L1pv),
                                           pe_add(pe_const(cp_scale(-6, PI2)),
                                                  pe_const(cp_mul(
                                                      cp_scale(24, IPI),
                                                      LOG2))))))))
    C = pe_add(pe_mul(pe_const(cp_scale(48, LOG2)), L1mv),
               pe_add(pe_mul(pe_const(cp_scale(-48, LOG2)), Lv),
                      pe_add(pe_const(cp_scale(-17, PI2)),
                             pe_const(cp_mul(
                                 cp_scale(24, LOG2),
                                 cp_add(LOG2, IPI))))))
    D = pe_const(cp_add(cp_scale(-7, PI2),
                        cp_mul(cp_scale(24, LOG2), LOG2)))
    return pe_add(pe_scale(d, pe_add(pe_scale(d, pe_add(pe_scale(d, A), B)), C)), D)


def compare_paper(name, mine, paper):
    """分量精确对表：mine/paper 均 {(u-词, v-词): CPoly}（已剔除零项）。
    返回问题列表（词、常幺、双方值）。"""
    bad = []
    keys = set(mine) | set(paper)
    for k in sorted(keys, key=lambda t: (len(t[0]) + len(t[1]), t)):
        mv = mine.get(k, cp_zero())
        pv = paper.get(k, cp_zero())
        for mono in set(mv) | set(pv):
            a = mv.get(mono, Fraction(0))
            b = pv.get(mono, Fraction(0))
            if a != b:
                bad.append("%s 词 %s 幺 %s: 我 %s vs 论文 %s"
                           % (name, _wstr(k), mono, a, b))
    return bad


def _wstr(k):
    return "G(%s;u)G(%s;v)" % (",".join(k[0]) or "()", ",".join(k[1]) or "()")


# ::Chapter:: 六、主流程

def _serialize_ws(WS):
    """词和表 → JSON 可序列化结构（06 装配输入）。"""
    out = {}
    for n, tab in WS.items():
        ents = []
        for (uw, vw), vec in tab.items():
            comps = []
            for c in vec:
                comps.append([[list(mono), str(v)]
                              for mono, v in sorted(c.items())])
            ents.append([list(uw), list(vw), comps])
        out[str(n)] = ents
    return {"delta": str(DELTA), "nord": NORD, "u_alphabet": U_ALPHABET,
            "v_alphabet": V_ALPHABET, "u_kernels": KERN_KEYS,
            "wordsum": out}


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    outdir = os.path.join(PATHS["CHI3_AMPRT"], "05_transport_mlchi3")
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    loglines = []
    failures = []

    def log(msg):
        loglines.append(msg)
        print(msg, flush=True)

    # [parse][merge]
    m_path = os.path.join(PATHS["CHI3_AMPRT"], "05_epsform_mlchi3",
                          "residues_eps.m")
    RF, XYu = parse_residues_m(m_path)
    RXYm = merge_xy(RF)
    badm = check_merge(RXYm, XYu)
    log("[merge] Python 合并 u 块 vs ResiduesXYu：不一致 %d 处" % len(badm))
    if badm:
        failures.append("[merge] 不一致 %d 处，首例 %s"
                        % (len(badm), str(badm[0])))

    # [c4x] 7 吹胀核
    KERN = build_kernels(RXYm)
    badk = check_kernels(KERN)
    log("[c4x] 7 段核 u 块 vs 论文印刷矩阵：不一致 %d 处" % len(badk))
    if badk:
        failures.append("[c4x] " + str(badk[0]) + "（共 %d）" % len(badk))

    # [t0] 边界乘子
    t0s = time.time()
    badt0 = check_t0()
    log("[t0] κ 乘子 vs kappa_acb 闭式残差：%.1fs，问题 %d 条"
        % (time.time() - t0s, len(badt0)))
    for s in badt0:
        log("     " + s)
    if badt0:
        failures.append("[t0] " + badt0[0])

    # 词和
    Wn = b04.W_numeric(7)
    bs = bvec_cpoly(Wn)
    t1s = time.time()
    WS = word_sum(KERN, bs)
    log("[ws] 词和展开完成：%.1fs（n=2: %d 项，n=3: %d 项）"
        % (time.time() - t1s, len(WS[2]), len(WS[3])))

    # [t1] f⁽¹⁾
    pf1 = paper_f1()
    nbad = 0
    for i in range(10):
        bad = compare_paper("f1[%d]" % (i + 1),
                            component_view(WS, 1, i), pf1[i])
        nbad += len(bad)
        for s in bad[:4]:
            log("     " + s)
        if bad:
            failures.append("[t1] f⁽¹⁾_{%d}（共 %d 处）" % (i + 1, len(bad)))
    log("[t1] f⁽¹⁾ 十分量 vs 论文 1949–1963：不一致 %d 处" % nbad)

    # [t2] f⁽²⁾ + f⁽³⁾
    pf2, pf3c = paper_f2_f3c()
    nbad = 0
    for i in range(10):
        bad = compare_paper("f2[%d]" % (i + 1),
                            component_view(WS, 2, i), pf2[i])
        nbad += len(bad)
        for s in bad[:4]:
            log("     " + s)
        if bad:
            failures.append("[t2] f⁽²⁾_{%d}（共 %d 处）" % (i + 1, len(bad)))
    log("[t2] f⁽²⁾ 十分量 vs 论文 3714–3802：不一致 %d 处" % nbad)

    # [t3] f⁽³⁾：接触 1,2,3＋GPL 分量 4..10
    pf3 = dict(pf3c)
    pf3.update(paper_f3_gpl(pf1, pf2, bs))
    nbad3 = 0
    for i in range(10):
        bad = compare_paper("f3[%d]" % (i + 1),
                            component_view(WS, 3, i), pf3[i])
        nbad3 += len(bad)
        for s in bad[:6]:
            log("     " + s)
        if bad:
            failures.append("[t3] f⁽³⁾_{%d}（共 %d 处）" % (i + 1, len(bad)))
    log("[t3] f⁽³⁾ 十分量 vs 论文 3717–3737＋3822–3979：不一致 %d 处" % nbad3)

    # 导出
    with open(os.path.join(outdir, "wordsum.json"), "w",
              encoding="utf-8", newline="\n") as f:
        json.dump(_serialize_ws(WS), f, ensure_ascii=False)
    with open(os.path.join(outdir, "transport_run.log"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("\n".join(loglines) + "\n")
    log("[done] %.1fs，失败 %d" % (time.time() - t0, len(failures)))
    return 0 if not failures else 2


if __name__ == "__main__":
    sys.exit(main())
