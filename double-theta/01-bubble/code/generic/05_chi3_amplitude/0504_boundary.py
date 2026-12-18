#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Check the residue matrices, common eigenvectors, gamma-function boundary data and the first two Laurent coefficients using embedded reference values."""

import os
import re
import sys
from fractions import Fraction

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_TASK_ROOT = os.path.normpath(os.path.join(_SCRIPT_DIR, "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))

from paths import PATHS  # noqa: E402

import sympy as sp  # noqa: E402


# ::Chapter:: 论文印刷件转录（指形矩阵、模式表、印刷目标）

eps, dl = sp.symbols("epsilon delta", positive=True)
Half = sp.S(1) / 2

# R̃_u ＝ ½·（论文 3512 行矩阵）；行 i、列 j 对应 f 基 e1..e10。
RTU_HALF = sp.Matrix([
    [4*dl, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 4*dl, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 4*dl, 0, 0, 0, 0, 0, 0, 0],
    [dl, 0, 0, 2*dl, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 4*(dl+1), 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 2*dl, 2*dl, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 4*(dl+2), 0, 0, 0],
    [0, 0, 0, 0, 0, 0, -2*dl, 2*dl, 0, 0],
    [0, -dl, 0, 0, 4*dl, 0, 0, 0, 2*dl, 0],
    [0, 0, -dl, 0, 0, 0, -4*dl, 0, 0, 2*dl]])
RTU = RTU_HALF * Half
# R̃_v ＝ 论文 3527 行矩阵（无 ½ 前置）。
RTV = sp.Matrix([
    [2*dl, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 2*dl, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 2*dl, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 2*dl, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 2*(dl+1), 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 2*(dl+1), 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 2*(dl+2), 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 2*(dl+2), 0, 0],
    [0, 0, 0, 0, 2*dl, -2*dl, 0, 0, 2*dl, 0],
    [0, 0, 0, 0, 0, 0, -2*dl, -2*dl, 0, 2*dl]])

# 模式表（论文 1440–1467 行）：Wcols[A-1] = [(位置 i, 系数), ...] 即 w_A 的非零元。
Wcols = [
    [(1, 1), (4, Half)],
    [(2, 1), (9, -Half)],
    [(3, 1), (10, -Half)],
    [(4, 1)],
    [(5, (dl + 2) / dl), (6, 1), (9, 2)],
    [(6, 1), (9, -dl)],
    [(7, -(dl + 4) / dl), (8, 1), (10, 2)],
    [(8, 1), (10, -dl / 2)],
    [(9, 1)],
    [(10, 1)]]
# 本征对 (r_A, s_A)，A=1..10（论文表）。
MODE_RS = [
    (2*dl, 2*dl), (2*dl, 2*dl), (2*dl, 2*dl),
    (dl, 2*dl),
    (2 + 2*dl, 2 + 2*dl),
    (dl, 2 + 2*dl),
    (4 + 2*dl, 4 + 2*dl),
    (dl, 4 + 2*dl),
    (dl, 2*dl),
    (dl, 2*dl)]

W = sp.zeros(10, 10)
for A, entries in enumerate(Wcols, 1):
    for i, val in entries:
        W[i - 1, A - 1] = val

# boxed b（论文 1852–1856 行）的 κ 系数矩阵 M_BOX：b_i = Σ_A M_BOX[i-1, A-1]·κ_A。
# 论文印刷式已代入 κ7=κ8=0（分量 7/8 置零、其余行不含 κ7/κ8 列贡献），
# 故恒等式应为 M_BOX＝W 去掉第 7/8 列，而非 M_BOX＝W 本身。
M_BOX = sp.zeros(10, 10)
M_BOX[0, 0] = 1
M_BOX[1, 1] = 1
M_BOX[2, 2] = 1
M_BOX[3, 0] = Half; M_BOX[3, 3] = 1
M_BOX[4, 4] = (dl + 2) / dl
M_BOX[5, 4] = 1; M_BOX[5, 5] = 1
M_BOX[8, 1] = -Half; M_BOX[8, 4] = 2; M_BOX[8, 5] = -dl; M_BOX[8, 8] = 1
M_BOX[9, 2] = -Half; M_BOX[9, 9] = 1

# 印刷对表目标（论文 1869–1877 行，generic δ）。
BP2 = sp.Matrix([2, 2, 0, -1, dl/(1 + dl), (dl + 2)/(1 + dl), 0, 0, (1 - dl)/(1 + dl), 0])
BP1 = sp.Matrix([
    -2*sp.I*sp.pi*dl - 4*sp.log(2),
    -2*sp.I*sp.pi*dl - 4*sp.log(2),
    0,
    sp.I*sp.pi*dl + 2*sp.log(2),
    -sp.I*sp.pi*dl**2/(1 + dl),
    -sp.I*sp.pi*dl*(dl + 2)/(1 + dl),
    0,
    0,
    -sp.I*sp.pi*dl*(1 - dl)/(1 + dl) - 2*sp.log(2),
    0])
# κ 极点表（论文 1861–1866 行）：lim_{ε→0} ε²κ。
K_POLE_TABLE = {1: sp.Integer(2), 2: sp.Integer(2), 4: sp.Integer(-2),
                5: dl**2/((dl + 1)*(dl + 2)), 6: 4/(dl + 2), 9: sp.Integer(2)}


# ::Chapter:: κ 闭式：截断式（Laurent 系数用）与全阶精确式（文档/数值交叉用）

# Γ(a+c·ε) 的相对 ε^1 截断：Γ(a)·(1+ψ(a)c·ε)。κ^{[−2]}/κ^{[−1]} 只需相对一阶，
# logΓ 高阶项全落在 κ^{[0]} 以上，故对目标两阶这是精确的。
def Gtr(a, c):
    return sp.gamma(a) * (1 + sp.polygamma(0, a) * c * eps)


# Γ(c·ε) ＝ Γ(1+cε)/(cε)：零点指标极点的精确因子化。
def G0(c):
    return Gtr(1, c) / (c * eps)


EMg = sp.exp((1 + 2*dl)*sp.EulerGamma*eps)      # B 内测度因子 e^{(1+2δ)γ_Eε}
EM = sp.exp(-sp.I*sp.pi*dl*eps)                 # e^{−iπδε}
T2 = sp.exp(2*sp.log(2)*eps)                    # 2^{2ε}
CD = 2*sp.sqrt(sp.pi)*EMg / Gtr(sp.S(3)/2, -1)  # 2√π e^{(1+2δ)γ_Eε}/Γ[d/2]，d/2＝3/2−ε


def Breg(b1, b2):
    """B_{b1b2}(3−2ε) 截断式（论文 937–941 行）。返回 (极点阶, 正则部)：
    零点指标 Γ(ε)／Γ(−ε) 已按 Γ(cε)=Γ(1+cε)/(cε) 提走 1/ε。"""
    sq = sp.sqrt(sp.pi)
    if (b1, b2) == (1, 1):
        return 0, sq*EMg*Gtr(-Half, 1)*Gtr(1, -1)**2/(sq**2*Gtr(2, -2))
    if (b1, b2) == (1, 2):
        # Γ(ε) 极点：Γ[(b1+b2−D)/2]＝Γ(ε)
        return 1, sq*EMg*Gtr(1, 1)*Gtr(1, -1)*Gtr(Half, -1)/(sq*Gtr(sp.S(3)/2, -2))
    if (b1, b2) == (1, 3):
        # Γ(−ε) 极点：Γ[(D−b2)/2]＝Γ(−ε)＝−Γ(1−ε)/ε
        return 1, -sq*EMg*Gtr(Half, 1)*Gtr(1, -1)**2/(sq*sp.gamma(sp.S(3)/2)*Gtr(1, -2))
    if (b1, b2) == (2, 2):
        return 0, sq*EMg*Gtr(Half, 1)*Gtr(Half, -1)**2/Gtr(1, -2)
    raise ValueError("未定义的 B 系数 (%s, %s)" % (b1, b2))


_B11 = Breg(1, 1); _B12 = Breg(1, 2); _B13 = Breg(1, 3); _B22 = Breg(2, 2)

# 极点阶 k（ε 幂）逐 κ 清点：
#   κ1: 1/ε²；κ2: (4ε−1)/ε × B12(1/ε) → ε^{−2}；κ3: 无极点；
#   κ4: ε × Γ(δε)²(ε^{−2}) × B13(ε^{−1}) → ε^{−2}；
#   κ5: Γ(2(1+δ)ε)Γ(2ε) 两极点 → ε^{−2}；κ6: Γ(δε)Γ((δ+2)ε) 两极点 → ε^{−2}；
#   κ7=κ8=0；κ9: ε × Γ(δε)² × B12 → ε^{−2}；κ10: ε² × Γ(δε)² → ε⁰。
K_POLE = {1: 2, 2: 2, 3: 0, 4: 2, 5: 2, 6: 2, 7: 0, 8: 0, 9: 2, 10: 0}

# 截断式 κ（含显式 1/ε 极点因子）；P_A = κ_A·ε^{k_A} 为正则式。
K_TRUNC = {
    1: -EM*Gtr(1, 2*dl)*(1 - 2*eps)**2*_B11[1]/eps**2,
    2: -EM*Gtr(1, 2*dl)*(4*eps - 1)*_B12[1]/eps**2,
    3: -EM*Gtr(1, 2*dl)*_B22[1],
    4: dl**2*eps*EM*G0(dl)**2*_B13[1]/eps,
    5: dl**2*T2/(dl + 2)*CD*EM*Gtr(2, -2)*G0(2 + 2*dl)*G0(2)
        * Gtr(1, -(dl + 2))/Gtr(1, -dl),
    6: dl*T2*CD*EM*G0(dl)*G0(dl + 2)*Gtr(2, -2),
    7: sp.S.Zero,
    8: sp.S.Zero,
    9: dl**2*eps*(1 - 4*eps)*EM*G0(dl)**2*_B12[1]/eps,
    10: -dl**2*eps**2*EM*G0(dl)**2*_B22[1]}


def Bex(b1, b2):
    """B_{b1b2}(D) 全阶精确式（论文 937–941 行，D=3−2ε；零点指标 Γ(cε) 直接保留）。
    b 类指标除 2 一律 sp.Rational——python 的 / 会落 Float，53 位精度污染
    sp.N 参考值（实测 [4] 卡在 2.68e−16＝2^−52 的硬底）。"""
    d = 3 - 2*eps
    return (sp.sqrt(sp.pi)*sp.exp((1 + 2*dl)*sp.EulerGamma*eps)
            * sp.gamma((sp.Rational(b1 + b2) - d)/2)
            * sp.gamma((d - sp.Rational(b1))/2)*sp.gamma((d - sp.Rational(b2))/2)
            / (sp.gamma(sp.Rational(b1, 2))*sp.gamma(sp.Rational(b2, 2))
               * sp.gamma(d - sp.Rational(b1 + b2, 2))))


# 全阶精确闭式（论文 1730–1845 行）：文档＋acb 交叉核对基准。
K_EXACT = {
    1: -sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(1 + 2*dl*eps)*(1 - 2*eps)**2/eps**2*Bex(1, 1),
    2: -sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(1 + 2*dl*eps)*(4*eps - 1)/eps*Bex(1, 2),
    3: -sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(1 + 2*dl*eps)*Bex(2, 2),
    4: dl**2*eps*sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(dl*eps)**2*Bex(1, 3),
    5: dl**2*sp.exp(2*eps*sp.log(2))/(dl + 2)*(2*sp.sqrt(sp.pi)
        * sp.exp((1 + 2*dl)*sp.EulerGamma*eps)/sp.gamma((3 - 2*eps)/2))
        * sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(2 - 2*eps)*sp.gamma(2*(1 + dl)*eps)
        * sp.gamma(2*eps)*sp.gamma(1 - (dl + 2)*eps)/sp.gamma(1 - dl*eps),
    6: dl*sp.exp(2*eps*sp.log(2))*(2*sp.sqrt(sp.pi)
        * sp.exp((1 + 2*dl)*sp.EulerGamma*eps)/sp.gamma((3 - 2*eps)/2))
        * sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(dl*eps)*sp.gamma((dl + 2)*eps)
        * sp.gamma(2 - 2*eps),
    7: sp.S.Zero,
    8: sp.S.Zero,
    9: dl**2*eps*(1 - 4*eps)*sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(dl*eps)**2*Bex(1, 2),
    10: -dl**2*eps**2*sp.exp(-sp.I*sp.pi*dl*eps)*sp.gamma(dl*eps)**2*Bex(2, 2)}

K_NAMES = {1: "kappa1", 2: "kappa2", 3: "kappa3", 4: "kappa4", 5: "kappa5",
           6: "kappa6", 7: "kappa7", 8: "kappa8", 9: "kappa9", 10: "kappa10"}


def kappa_series():
    """κ_A 的 (ε^{−2} 系数, ε^{−1} 系数)：P=κ·ε^k 正则式取 0/1 次系数。
    同时自证 P 无负幂（极点阶清点正确）。返回 ({A: (m2, m1)}, 问题列表)。"""
    out, bad = {}, []
    for A in range(1, 11):
        if A in (7, 8):
            out[A] = (sp.S.Zero, sp.S.Zero)
            continue
        P = sp.expand(K_TRUNC[A]*eps**K_POLE[A])
        ser = sp.expand(sp.series(P, eps, 0, 2).removeO())
        for j in (-2, -1):
            if ser.coeff(eps, j) != 0:
                bad.append("%s 残留负幂 ε^%d（极点阶清点错误）" % (K_NAMES[A], j))
        c0, c1 = ser.coeff(eps, 0), ser.coeff(eps, 1)
        if sp.expand(ser - c0 - c1*eps) != 0:
            bad.append("%s 级数截断意外（应恰为 0+1 阶）" % K_NAMES[A])
        if K_POLE[A] == 2:
            out[A] = (c0, c1)
        else:
            out[A] = (sp.S.Zero, sp.S.Zero)
    return out, bad


# ::Chapter:: acb 数值求值器（论文闭式直译；05 输运复用）

from flint import acb, arb, ctx  # noqa: E402


def _qfr(fr):
    """Fraction/int → acb（当前 ctx.prec；避免依赖 acb(Fraction) 隐式转换）。"""
    if isinstance(fr, acb):
        return fr
    if isinstance(fr, Fraction):
        return acb(fr.numerator)/acb(fr.denominator)
    return acb(fr)


_CONST_CACHE = {}


def _flint_constants(prec):
    """π、log2、γ_E 的 acb 常量（按 prec 缓存）。arb.euler 不可用时走
    −digamma(1) 回退；再不可用报错（不引入 mpmath）。"""
    if prec in _CONST_CACHE:
        return _CONST_CACHE[prec]
    old = ctx.prec
    ctx.prec = prec
    try:
        pi_c = acb(arb.pi())
        l2_c = acb(arb.log2()) if hasattr(arb, "log2") else acb(2).log()
        if hasattr(arb, "euler"):
            ge_c = acb(arb.euler())
        elif hasattr(acb, "digamma"):
            ge_c = -acb(1).digamma()
        else:
            raise RuntimeError("python-flint 缺 EulerGamma 常量入口（arb.euler/acb.digamma）")
    finally:
        ctx.prec = old
    _CONST_CACHE[prec] = (pi_c, l2_c, ge_c)
    return _CONST_CACHE[prec]


def kappa_acb(A, ev, dv, prec=200):
    """κ_A(ε,δ) 的 acb 数值版（论文闭式直译，Γ 用 acb.gamma）。
    ev/dv 可为 Fraction/int/acb；prec 单位 bit（缺省 200≈60 位，README 内部口径）。"""
    if A in (7, 8):
        return acb(0)
    old = ctx.prec
    ctx.prec = prec
    try:
        E, D = _qfr(ev), _qfr(dv)
        pi_c, l2_c, ge_c = _flint_constants(prec)
        one = acb(1)

        def G(z):
            return z.gamma()

        EMv = (-pi_c*acb(0, 1)*D*E).exp()
        EMgv = ((one + 2*D)*ge_c*E).exp()
        T2v = (2*E*l2_c).exp()
        d = 3 - 2*E
        h1, h3 = _qfr(Fraction(1, 2)), _qfr(Fraction(3, 2))

        def Bcf(b1, b2):
            fb1, fb2 = _qfr(Fraction(b1, 2)), _qfr(Fraction(b2, 2))
            return (pi_c.sqrt()*EMgv*G(_qfr(Fraction(b1 + b2, 2)) - d/2)
                    * G(d/2 - fb1)*G(d/2 - fb2)/(G(fb1)*G(fb2)*G(d - fb1 - fb2)))

        B11, B12 = Bcf(1, 1), Bcf(1, 2)
        B13, B22 = Bcf(1, 3), Bcf(2, 2)
        CDv = 2*pi_c.sqrt()*EMgv/G(h3 - E)
        if A == 1:
            val = -EMv*G(1 + 2*D*E)*(1 - 2*E)**2/E**2*B11
        elif A == 2:
            val = -EMv*G(1 + 2*D*E)*(4*E - 1)/E*B12
        elif A == 3:
            val = -EMv*G(1 + 2*D*E)*B22
        elif A == 4:
            val = D**2*E*EMv*G(D*E)**2*B13
        elif A == 5:
            val = (D**2*T2v/(D + 2))*CDv*EMv*G(2 - 2*E)*G(2*(1 + D)*E)*G(2*E) \
                * G(1 - (D + 2)*E)/G(1 - D*E)
        elif A == 6:
            val = D*T2v*CDv*EMv*G(D*E)*G((D + 2)*E)*G(2 - 2*E)
        elif A == 9:
            val = D**2*E*(1 - 4*E)*EMv*G(D*E)**2*B12
        elif A == 10:
            val = -D**2*E**2*EMv*G(D*E)**2*B22
        else:
            raise ValueError("κ 序号 A=%s 越界" % A)
        return val
    finally:
        ctx.prec = old


def W_numeric(dv):
    """W 的 10×10 有理矩阵（δ 取有理数 dv；Fraction 精确）。"""
    dfr = Fraction(dv)
    mat = [[Fraction(0)]*10 for _ in range(10)]
    for A, entries in enumerate(Wcols, 1):
        for i, val in entries:
            v = sp.sympify(val).subs(dl, dfr)
            num, den = v.as_numer_denom()
            mat[i - 1][A - 1] = Fraction(int(num), int(den))
    return mat


def bvec_acb(ev, dv, prec=200):
    """角点边值向量 b(ε,δ)＝W·κ（10 维 acb 列表）。dv 须有理（W 条目精确有理）。"""
    Wn = W_numeric(dv)
    kv = [kappa_acb(A, ev, dv, prec) for A in range(1, 11)]
    out = []
    old = ctx.prec
    ctx.prec = prec
    try:
        for i in range(10):
            s = acb(0)
            for A in range(10):
                if Wn[i][A] != 0:
                    s = s + _qfr(Wn[i][A])*kv[A]
            out.append(s)
    finally:
        ctx.prec = old
    return out


_DEC_RE = re.compile(r"^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$")


def _dec_to_frac(s):
    """十进制字符串 → Fraction（逐位精确；支持 e 记号）。"""
    m = _DEC_RE.match(s.strip())
    if not m or (not m.group(2) and not m.group(3)):
        raise ValueError("非十进制数串：%r" % s)
    sign, ip, fp, ex = m.groups()
    num = int((ip or "0") + (fp or ""))
    den = 10**len(fp or "")
    f = Fraction(num, den)
    if ex:
        f = f*Fraction(10)**int(ex)
    return f if sign != "-" else -f


def sympy_to_acb(val, prec):
    """sympy 高精度数值（sp.N 产物，含 I）→ acb：re/im 十进制串逐位解析成
    Fraction（保留 sp.N 的全部有效位，不再二次 N 截断）。"""
    old = ctx.prec
    ctx.prec = prec
    try:
        re_f = _dec_to_frac(str(sp.re(val)))
        im_f = _dec_to_frac(str(sp.im(val)))
        return _qfr(re_f) + acb(0, 1)*_qfr(im_f)
    finally:
        ctx.prec = old


# ::Chapter:: 主流程：符号自洽检查＋对表＋数值交叉＋落盘


def _zero(expr):
    return sp.simplify(sp.cancel(sp.expand(expr))) == 0


def _disp(expr):
    """展示用字符串：cancel 归并有理分式（级数原式可能留未合并分母）。"""
    return sp.sstr(sp.cancel(sp.expand(sp.sympify(expr))))


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    rt = PATHS["CHI3_AMPRT"]
    outdir = os.path.join(rt, "04_boundary")
    os.makedirs(outdir, exist_ok=True)
    loglines = []

    def log(msg):
        loglines.append(msg)
        print(msg)

    failures = []

    # [1] 指形矩阵与模式表自洽
    comm = RTU*RTV - RTV*RTU
    if any(sp.simplify(sp.expand(comm[i, j])) != 0 for i in range(10) for j in range(10)):
        failures.append("[R̃_u, R̃_v] ≠ 0")
    eig_bad = []
    for A in range(10):
        col = W[:, A]
        ru, rv = MODE_RS[A]
        for Mtx, ev_, tag in ((RTU, ru, "u"), (RTV, rv, "v")):
            diff = Mtx*col - ev_*col
            if any(sp.simplify(sp.cancel(sp.expand(diff[i]))) != 0 for i in range(10)):
                eig_bad.append("w%d 的 R̃_%s 本征关系失配" % (A + 1, tag))
    failures.extend(eig_bad)
    rr, ss = sp.symbols("r s")
    cp_u = sp.expand(sp.det(rr*sp.eye(10) - RTU)) - sp.expand(
        (rr - dl)**5*(rr - 2*dl)**3*(rr - 2 - 2*dl)*(rr - 4 - 2*dl))
    cp_v = sp.expand(sp.det(ss*sp.eye(10) - RTV)) - sp.expand(
        (ss - 2*dl)**6*(ss - 2 - 2*dl)**2*(ss - 4 - 2*dl)**2)
    if sp.simplify(sp.expand(cp_u)) != 0:
        failures.append("det(r−R̃_u) 特征多项式不符")
    if sp.simplify(sp.expand(cp_v)) != 0:
        failures.append("det(s−R̃_v) 特征多项式不符")
    if sp.simplify(sp.cancel(sp.together(sp.det(W)))) == 0:
        failures.append("det W = 0（模式表非基）")
    # boxed b 已代入 κ7=κ8=0：M_BOX 应＝W 的 7/8 列清零版；且 W 的 7/8 行
    # 只在 7/8 列有支撑（论文由 κ7=κ8=0 置 b_7=b_8=0 的前提）。
    W_k78 = W.copy()
    W_k78[:, 6] = sp.zeros(10, 1)
    W_k78[:, 7] = sp.zeros(10, 1)
    mbox_bad = any(sp.simplify(sp.cancel(sp.expand(M_BOX[i, j] - W_k78[i, j]))) != 0
                   for i in range(10) for j in range(10))
    supp78_bad = any(W[i, j] != 0 for i in (6, 7) for j in range(10)
                     if j not in (6, 7))
    if mbox_bad:
        failures.append("boxed b 的 κ 系数矩阵 ≠ W（κ7=κ8=0 代入后）")
    if supp78_bad:
        failures.append("W 的 7/8 行在 κ7/κ8 之外有支撑（b_7=b_8=0 前提不成立）")
    log("[1] 指形矩阵/模式表自洽：对易子 0、本征关系 %d/10×2、特征多项式 2 条、"
        "det W≠0、boxed b κ 系数矩阵＝W（κ7=κ8=0 代入后）＋W 7/8 行支撑限于 7/8 列"
        % (10 - len(eig_bad)))

    # [2] κ Laurent 系数与极点表（kappa_series 内含 P 无负幂自证＝κ3/κ10
    #     无 [−2]/[−1] 阶、各 κ 极点阶清点正确的实质检查）
    n0 = len(failures)
    kser, kbad = kappa_series()
    failures.extend(kbad)
    for A, ref in K_POLE_TABLE.items():
        if not _zero(kser[A][0] - sp.sympify(ref)):
            failures.append("κ%d 极点不符：得 %s，论文 %s" % (A, kser[A][0], ref))
    ge_bad = [K_NAMES[A] for A in range(1, 11)
              for c in kser[A]
              if sp.sympify(c).coeff(sp.EulerGamma) != 0
              and not _zero(sp.sympify(c).coeff(sp.EulerGamma))]
    if ge_bad:
        failures.append("γ_E 未消：%s" % ",".join(ge_bad))
    log("[2] κ 系数提取：极点表 6 项、极点阶自证 %d 项问题、γ_E 全消（20 系数）"
        "——新增问题 %d 项" % (len(kbad), len(failures) - n0))

    # [3] b^{[−2]}/b^{[−1]} 对表（正式目标）
    km2 = sp.Matrix([kser[A][0] for A in range(1, 11)])
    km1 = sp.Matrix([kser[A][1] for A in range(1, 11)])
    bm2, bm1 = W*km2, W*km1
    b_rows = []
    for i in range(10):
        d2 = _zero(bm2[i] - BP2[i])
        d1 = _zero(bm1[i] - BP1[i])
        if not d2:
            failures.append("b^{[−2]} 分量 %d 不符：得 %s" % (i + 1, bm2[i]))
        if not d1:
            failures.append("b^{[−1]} 分量 %d 不符：得 %s" % (i + 1, bm1[i]))
        b_rows.append((i + 1, bm2[i], bm1[i], BP2[i], BP1[i], d2 and d1))
    log("[3] b^{[−2]}/b^{[−1]} 对表：20 分量符号恒等，"
        "失败 %d" % sum(0 if r[5] else 1 for r in b_rows))

    # [4] acb 求值器定点交叉（sympy 全阶闭式 sp.N 基准）；全程 400 bit
    ev0, dv0 = Fraction(1, 13), Fraction(7)
    spot = []
    old = ctx.prec
    ctx.prec = 400
    try:
        for A in (1, 2, 3, 4, 5, 6, 9, 10):
            ours = kappa_acb(A, ev0, dv0, prec=400)
            ref = sympy_to_acb(sp.N(K_EXACT[A].subs({eps: sp.Rational(1, 13),
                                                     dl: sp.Integer(7)}), 110), 400)
            rel = (abs(ours - ref)/abs(ref)).upper()
            ok = float(rel) <= 1e-30
            spot.append((A, float(rel), ok))
            if not ok:
                failures.append("κ%d acb/sympy 交叉 rel=%s" % (A, rel))
    finally:
        ctx.prec = old
    log("[4] acb 定点交叉（ε=1/13、δ=7，prec=400 bit）：max rel %.3e"
        % max(s[1] for s in spot))

    # 落盘：κ 系数表＋b 对表表＋正式报告
    with open(os.path.join(outdir, "kappa_series.tsv"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("A\tname\tpole_k\tkappa_m2\tkappa_m1\n")
        for A in range(1, 11):
            f.write("%d\t%s\t%d\t%s\t%s\n" % (
                A, K_NAMES[A], K_POLE[A], _disp(kser[A][0]),
                _disp(kser[A][1])))
    with open(os.path.join(outdir, "b_compare.tsv"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("i\tb_m2\tb_m1\tpaper_m2\tpaper_m1\tidentical\n")
        for i, m2, m1, p2, p1, ok in b_rows:
            f.write("%d\t%s\t%s\t%s\t%s\t%s\n" % (
                i, _disp(m2), _disp(m1), _disp(p2), _disp(p1),
                "1" if ok else "0"))

    verdict = "PASS" if not failures else "FAIL"
    rep = ["# 04 边界对表报告（κ 闭式 → b^{[−2]}/b^{[−1]}）",
           "",
           "结论：**%s**（失败项 %d）" % (verdict, len(failures)),
           "",
           "## [1] 论文边界机制自洽（符号，generic δ）",
           "- [R̃_u, R̃_v] = 0（指形矩阵 3512/3527 行转录）",
           "- R̃_u/R̃_v × w_A = (r_A, s_A)·w_A：10 列 × 2 矩阵全过",
           "- 特征多项式（1427–1433 行）：det(r−R̃_u)、det(s−R̃_v) 逐项恒等",
           "- det W ≠ 0；boxed b（1852–1856 行）κ 系数矩阵 ＝ W 的 7/8 列清零版"
           "（印刷式已代入 κ7=κ8=0；W 7/8 行支撑限于 7/8 列，双转录互证）",
           "",
           "## [2] κ 极点结构（1861–1867 行）",
           "- lim ε²κ：κ1=2、κ2=2、κ4=−2、κ6=4/(δ+2)、κ5=δ²/((δ+1)(δ+2))、κ9=2",
           "- κ3、κ10 无 [−2]/[−1] 阶（起于 ε⁰）；κ7=κ8=0",
           "- γ_E 全消（测度归一化主张，1883–1889 行）：20 个系数零残留",
           "",
           "## [3] b^{[−2]}/b^{[−1]} 对表（1869–1877 行印刷值，generic δ 符号精确）",
           "",
           "| i | b^{[−2]}（本文实现） | b^{[−1]}（本文实现） | 恒等 |",
           "|---|---|---|---|"]
    for i, m2, m1, p2, p1, ok in b_rows:
        rep.append("| %d | `%s` | `%s` | %s |" % (i, _disp(m2), _disp(m1),
                                                  "√" if ok else "×"))
    rep += ["",
            "## [4] acb 求值器交叉（ε=1/13、δ=7、400 bit vs sympy N 110 位）",
            "",
            "| κ | rel 差 |", "|---|---|"]
    for A, rel, ok in spot:
        rep.append("| κ%d | %.3e |" % (A, rel))
    rep += ["",
            "中间表：results_temp/04_boundary/{kappa_series.tsv, b_compare.tsv}；"
            "求值器 kappa_acb/bvec_acb 供 05 输运复用。"]
    if failures:
        rep += ["", "## 失败项", ""] + ["- " + x for x in failures]
    _write(os.path.join(PATHS["CHI3_AMP"], "results", "04_boundary_report.md"),
           "\n".join(rep) + "\n")
    _write(os.path.join(outdir, "04_boundary_run.log"), "\n".join(loglines) + "\n")
    log("[5] %s（报告 results/04_boundary_report.md）" % verdict)
    return 0 if not failures else 2


if __name__ == "__main__":
    sys.exit(main())
