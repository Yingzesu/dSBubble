#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0501_expand.py —— stage 01：S_χ³ → 论文框架成员的有序展开。

任务（check_04_cde_paper_mlchi3 管线第 1 步）：
  把论文 Eq.(phys-ml-integral)（manuscript ）的四分量 SK 积分 S_χ³(δ)
  展开为论文框架成员：
    (++) → J^top_{a1,a2;b1,b2}(E1,E2)（θ(Δ) 支，swap=0）
           与 J^top_{a1,a2;b1,b2}(E2,E1)（θ(−Δ) 支经 τ1↔τ2、E1↔E2 换元，swap=1）；
           成员定义＝pp-ordered-integral（manuscript 
           z3=E1−z1−z2、z4=E2+z1+z2，pp-energy-denominators 828–830）
    (+−) → Γ(n1+δε)Γ(n2+δε)·J^{(+-)}[n1,n2;b1,b2]；
           成员定义＝pm-regulated-J-family（manuscript 
           z3=E1+z1+z2、z4=E2+z1+z2，baikov+- 588）
  成员系数为 Gauss 有理数（cre+i·cim 列）；E 幂单列（p1,p2∈{0,1}）；
  δε 只进 Γ 与成员定义，不进系数（表与 δε 无关）。
  (−−)/(−+) 不出表：A_{−−}=conj(A_{++})、A_{−+}=conj(A_{+−}) 逐点验证后，
  S_χ³ = 8[Re A_{+−} − Re A_{++}]。
自检（python-flint acb，prec=120；判定阈 1e−20）：
  (a) 逐 θ 腔随机有理点：论文传播子直乘（G^χ 四式，manuscript ）
      vs 单项式表×相位——被积函数恒等；
  (b) (−−)=conj(++)、(−+)=conj(+−) 逐点恒等；
  (c) SK 权重和 4Σ(−σ1σ2)I_σ = 8[Re I_{+−} − Re I_{++}] 逐点恒等；
  (d) pp 成员表回代（含 τ 换元支）＝原始被积函数（验证折算+换元+聚合）；
  (e) 指标范围 a∈[−4,−1]、b∈[1,3]、n∈[−3,0]（对论文 2610–2617 的声明）。
输出（CHI3_AMPRT ＝ 01-bubble/code/generic/05_chi3_amplitude/results_temp/）：
  pp_expansion.tsv / pm_expansion.tsv / expand_report.txt
"""
import os
import sys
import random
from fractions import Fraction
from collections import defaultdict

_TASK_ROOT = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import PATHS

from flint import acb, ctx

ctx.prec = 120

OUT_DIR = PATHS["CHI3_AMPRT"]
os.makedirs(OUT_DIR, exist_ok=True)

I = acb(0, 1)
DEU = Fraction(7, 13)          # 自检数值点的 δε（δ=7、ε=1/13 探针）；表本身与 δε 无关
THRESH = 1e-20                 # 判定阈（120 位下舍入水平远低于此）
TOL_REL = Fraction(1, 10 ** 20)

# ---------------------------------------------------------------------------
# 单项式引擎：m = (c, ipow, pw)。c 为正有理系数；ipow∈{0,1,2,3} 为 I 的幂
# （符号折进 ipow+2）；pw = (t1, t2, z1p, z2p, e1p, e2p) 六个底的整数幂。
# ---------------------------------------------------------------------------
T1, T2, Z1, Z2, E1, E2 = range(6)


def mono_one():
    return (Fraction(1), 0, (0,) * 6)


def mono_mul(m, n):
    return (m[0] * n[0], (m[1] + n[1]) % 4,
            tuple(a + b for a, b in zip(m[2], n[2])))


def lin_factor(ipow, base_idx, tau_idx):
    """因子 (1 + i^{ipow}·base·tau) 的二项：常数项＋一次项（c=1）。"""
    pw = [0] * 6
    pw[base_idx] += 1
    pw[tau_idx] += 1
    return [mono_one(), (Fraction(1), ipow % 4, tuple(pw))]


def ext_terms(sigma, tau_idx, e_idx):
    """外因子 (1 − iσEτ)：线性项 −iσ ＝ i^3（σ=+1）/ i^1（σ=−1）。"""
    return lin_factor(3 if sigma == 1 else 1, e_idx, tau_idx)


def zend_terms(s, z_idx, tau_idx):
    """线端因子 (1 + s·izτ)：+i＝i^1（s=+1）/ −i＝i^3（s=−1）。"""
    return lin_factor(1 if s == 1 else 3, z_idx, tau_idx)


def line_const(z_idx):
    """每条线 1/(2z^3)。"""
    pw = [0] * 6
    pw[z_idx] = -3
    return (Fraction(1, 2), 0, tuple(pw))


# G_{σ1σ2} 的支路（对 manuscript 逐式转写）：
#   每支 (s1, s2, p, chamber)：线端符号 s（τ1 端、τ2 端）、相位符号 p
#   （相位＝e^{i p z (τ1−τ2)}），chamber：+1↔θ(τ1−τ2)、−1↔θ(τ2−τ1)、0↔无 θ。
BRANCHES = {
    "++": [(+1, -1, -1, +1), (-1, +1, +1, -1)],
    "--": [(-1, +1, +1, +1), (+1, -1, -1, -1)],
    "+-": [(-1, +1, +1, 0)],
    "-+": [(+1, -1, -1, 0)],
}


def branch_monomials(sigma1, sigma2, br):
    """一支的 64 个单项式（6 个双值因子展开）与相位系数。

    返回 (monos, phi1, phi2)：φ1 = σ1E1 + p(z1+z2)、φ2 = σ2E2 − p(z1+z2)，
    各表示为 (cE1, cE2, cz1, cz2) 有理系数。
    """
    s1, s2, p, _ch = br
    base = mono_mul(line_const(Z1), line_const(Z2))
    factors = [ext_terms(sigma1, T1, E1), ext_terms(sigma2, T2, E2),
               zend_terms(s1, Z1, T1), zend_terms(s2, Z1, T2),
               zend_terms(s1, Z2, T1), zend_terms(s2, Z2, T2)]
    monos = [base]
    for terms in factors:
        monos = [mono_mul(m, t) for m in monos for t in terms]
    assert len(monos) == 64
    phi1 = (sigma1, 0, p, p)
    phi2 = (0, sigma2, -p, -p)
    return monos, phi1, phi2


def comp_branches(ss):
    s1v = 1 if ss[0] == "+" else -1
    s2v = 1 if ss[1] == "+" else -1
    return s1v, s2v, BRANCHES[ss]


# ---------------------------------------------------------------------------
# acb 数值工具
# ---------------------------------------------------------------------------

def fa(x):
    """Fraction → acb。"""
    return acb(x.numerator) / acb(x.denominator)


def ipow_val(ip):
    return I ** (ip % 4)


def mono_value(m, pt):
    """单项式在数值点的值（不含相位）。pt：六底 Fraction。"""
    v = fa(m[0]) * ipow_val(m[1])
    bases = (pt["t1"], pt["t2"], pt["z1"], pt["z2"], pt["e1"], pt["e2"])
    for k in range(6):
        if m[2][k]:
            v = v * (fa(bases[k]) ** m[2][k])
    return v


def branch_phase(phi1, phi2, pt):
    arg1 = (phi1[0] * pt["e1"] + phi1[1] * pt["e2"]
            + phi1[2] * pt["z1"] + phi1[3] * pt["z2"])
    arg2 = (phi2[0] * pt["e1"] + phi2[1] * pt["e2"]
            + phi2[2] * pt["z1"] + phi2[3] * pt["z2"])
    return (I * (fa(arg1) * fa(pt["t1"]) + fa(arg2) * fa(pt["t2"]))).exp()


def meas_value(pt):
    m1 = ((fa(-pt["t1"])).log() * fa(Fraction(-4) + DEU)).exp()
    m2 = ((fa(-pt["t2"])).log() * fa(Fraction(-4) + DEU)).exp()
    return m1 * m2


def g_chi_direct(ss, z, pt):
    """论文 G^χ_{ss}(z;τ1,τ2)（manuscript H=1）直乘式。"""
    zc, ta, tb = fa(z), fa(pt["t1"]), fa(pt["t2"])

    def zf(s, t):
        return acb(1) + s * I * zc * t

    def ph(s):
        return (s * I * zc * (ta - tb)).exp()

    if ss == "++":
        val = (zf(+1, ta) * zf(-1, tb) * ph(-1) * (1.0 if pt["t1"] > pt["t2"] else 0.0)
               + zf(-1, ta) * zf(+1, tb) * ph(+1) * (1.0 if pt["t2"] > pt["t1"] else 0.0))
    elif ss == "--":
        val = (zf(-1, ta) * zf(+1, tb) * ph(+1) * (1.0 if pt["t1"] > pt["t2"] else 0.0)
               + zf(+1, ta) * zf(-1, tb) * ph(-1) * (1.0 if pt["t2"] > pt["t1"] else 0.0))
    elif ss == "+-":
        val = zf(-1, ta) * zf(+1, tb) * ph(+1)
    else:
        val = zf(+1, ta) * zf(-1, tb) * ph(-1)
    return val / (2 * zc ** 3)


def lhs_direct(ss, pt):
    """论文被积函数直乘：measure·外因子·外相位·G(z1)·G(z2)。"""
    sigma1 = 1 if ss[0] == "+" else -1
    sigma2 = 1 if ss[1] == "+" else -1
    v1 = (acb(1) - sigma1 * I * fa(pt["e1"]) * fa(pt["t1"])) \
        * (sigma1 * I * fa(pt["e1"]) * fa(pt["t1"])).exp()
    v2 = (acb(1) - sigma2 * I * fa(pt["e2"]) * fa(pt["t2"])) \
        * (sigma2 * I * fa(pt["e2"]) * fa(pt["t2"])).exp()
    return (meas_value(pt) * v1 * v2
            * g_chi_direct(ss, pt["z1"], pt) * g_chi_direct(ss, pt["z2"], pt))


def lhs_expan(ss, pt):
    """展开侧同一被积函数：Σ支路 θ·相位·Σ单项式。"""
    sigma1, sigma2, brs = comp_branches(ss)
    total = acb(0)
    chamber = 1 if pt["t1"] > pt["t2"] else (-1 if pt["t2"] > pt["t1"] else 0)
    for br in brs:
        ch = br[3]
        if ch != 0 and ch != chamber:
            continue
        monos, phi1, phi2 = branch_monomials(sigma1, sigma2, br)
        ms = acb(0)
        for m in monos:
            ms = ms + mono_value(m, pt)
        total = total + branch_phase(phi1, phi2, pt) * ms
    return total * meas_value(pt)


# ---------------------------------------------------------------------------
# 成员折算（论文框架）
# ---------------------------------------------------------------------------

def gau(c, ip):
    """(有理数 c, i 的幂) → Gauss 有理数 (re, im)。"""
    ip %= 4
    if ip == 0:
        return (c, Fraction(0))
    if ip == 1:
        return (Fraction(0), c)
    if ip == 2:
        return (-c, Fraction(0))
    return (Fraction(0), -c)


def gau_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def gau_str(g):
    return "%s\t%s" % (g[0], g[1])


def build_pp_table():
    """(++)(两支) → 成员表 {(swap,a1,a2,b1,b2,p1,p2): Gauss}。

    θ(Δ) 支：直接折算，swap=0；
    θ(−Δ) 支：先 τ1↔τ2 幂交换（E 幂不动），成员取 J^top(E2,E1)，swap=1。
    折算：τ^t(−τ)^{−4+deu} = (−1)^t(−τ)^{t−4+deu}，a_i=t_i−4、b_i=−z_i 幂，
    系数 = c·(−1)^{t1+t2}·i^{ipow−(a1+a2)}（i^{a1+a2} 归一化见 pp-ordered-integral）。
    """
    table = defaultdict(lambda: (Fraction(0), Fraction(0)))
    sigma1, sigma2, brs = comp_branches("++")
    for br in brs:
        swap = 0 if br[3] == 1 else 1
        monos, _phi1, _phi2 = branch_monomials(sigma1, sigma2, br)
        for m in monos:
            c, ip, pw = m
            if swap:
                pw = (pw[1], pw[0], pw[2], pw[3], pw[4], pw[5])
            t1, t2, z1p, z2p, p1, p2 = pw
            a1, a2, b1, b2 = t1 - 4, t2 - 4, -z1p, -z2p
            ipf = (ip - (a1 + a2)) % 4
            sign = 1 if (t1 + t2) % 2 == 0 else -1
            key = (swap, a1, a2, b1, b2, p1, p2)
            table[key] = gau_add(table[key], gau(c * sign, ipf))
    return {k: v for k, v in table.items() if v != (Fraction(0), Fraction(0))}


def build_pm_table():
    """(+−) → 成员表 {(n1,n2,b1,b2,p1,p2): Gauss}。

    时间积分逐顶点因子化（pm-time-integrals 569–573）：
      τ1 端 e^{+iz3τ1} → e^{−iπ(n1+δε)/2}Γ(n1+δε)/z3^{n1+δε}；
      τ2 端 e^{−iz4τ2} → e^{+iπ(n2+δε)/2}Γ(n2+δε)/z4^{n2+δε}；
    两顶点 δε 相位相消，净 i 幂 = i^{ipow−n1+n2}；Γ 留符号化、由行号携带。
    折算：n_i = t_i−3、b_i = −z_i 幂、系数 = c·(−1)^{t1+t2}·i^{ipow−n1+n2}。
    """
    table = defaultdict(lambda: (Fraction(0), Fraction(0)))
    sigma1, sigma2, brs = comp_branches("+-")
    for br in brs:
        monos, _phi1, _phi2 = branch_monomials(sigma1, sigma2, br)
        for m in monos:
            c, ip, pw = m
            t1, t2, z1p, z2p, p1, p2 = pw
            n1, n2, b1, b2 = t1 - 3, t2 - 3, -z1p, -z2p
            ipf = (ip - n1 + n2) % 4
            sign = 1 if (t1 + t2) % 2 == 0 else -1
            key = (n1, n2, b1, b2, p1, p2)
            table[key] = gau_add(table[key], gau(c * sign, ipf))
    return {k: v for k, v in table.items() if v != (Fraction(0), Fraction(0))}


# ---------------------------------------------------------------------------
# 回代检查：(++) 成员表 → 被积函数（验证折算+换元+聚合）
# ---------------------------------------------------------------------------

def pp_roundtrip(pt, table):
    chamber = 1 if pt["t1"] > pt["t2"] else -1
    total = acb(0)
    z1c, z2c = fa(pt["z1"]), fa(pt["z2"])
    for (swap, a1, a2, b1, b2, p1, p2), (cre, cim) in table.items():
        if swap == 0 and chamber != 1:
            continue
        if swap == 1 and chamber != -1:
            continue
        cc = fa(cre) + I * fa(cim)
        ep = (fa(pt["e1"]) ** p1) * (fa(pt["e2"]) ** p2)
        if swap == 0:
            # J^top 支 (E1,E2)：θ(τ1−τ2)，z3=E1−z1−z2、z4=E2+z1+z2
            j = (ipow_val(a1 + a2)
                 * (fa(-pt["t1"]).log() * fa(Fraction(a1) + DEU)).exp()
                 * (fa(-pt["t2"]).log() * fa(Fraction(a2) + DEU)).exp()
                 * (I * (fa(pt["e1"] - pt["z1"] - pt["z2"]) * fa(pt["t1"])
                         + fa(pt["e2"] + pt["z1"] + pt["z2"]) * fa(pt["t2"]))).exp()
                 / (z1c ** b1 * z2c ** b2))
        else:
            # swap 支：换元后成员在 (τ2,τ1) 取值，J 参数 (E2,E1)
            j = (ipow_val(a1 + a2)
                 * (fa(-pt["t2"]).log() * fa(Fraction(a1) + DEU)).exp()
                 * (fa(-pt["t1"]).log() * fa(Fraction(a2) + DEU)).exp()
                 * (I * (fa(pt["e2"] - pt["z1"] - pt["z2"]) * fa(pt["t2"])
                         + fa(pt["e1"] + pt["z1"] + pt["z2"]) * fa(pt["t1"]))).exp()
                 / (z1c ** b1 * z2c ** b2))
        total = total + cc * ep * j
    return total


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

def rand_pt(rng, scale=1):
    q = 1000
    t1 = Fraction(rng.randint(-900, -500), q) * scale
    t2 = Fraction(rng.randint(-2000, -1500), q) * scale
    if rng.random() < 0.5:
        t1, t2 = t2, t1
    return {"t1": t1, "t2": t2,
            "z1": Fraction(rng.randint(600, 2500), q),
            "z2": Fraction(rng.randint(600, 2500), q),
            "e1": Fraction(rng.randint(600, 3000), q),
            "e2": Fraction(rng.randint(600, 3000), q)}


def main():
    rng = random.Random(20261125)
    pts = [rand_pt(rng) for _ in range(6)] + [rand_pt(rng, 3) for _ in range(3)]
    log = []

    def say(s):
        log.append(s)
        print(s)

    # ---- 检查 (a)：逐分量被积函数恒等（直乘 vs 展开） ----
    worst = 0.0
    for pt in pts:
        for ss in ("++", "+-", "-+", "--"):
            lhs, rhs = lhs_direct(ss, pt), lhs_expan(ss, pt)
            res = lhs - rhs
            mag = float(abs(lhs)) or 1.0
            worst = max(worst, float(abs(res)) / mag)
    say("[a] propagator-direct vs monomial expansion, %d pts x 4 comps: "
        "max rel %.3e" % (len(pts), worst))
    ok_a = worst < THRESH

    # ---- 检查 (b)：共轭恒等 ----
    worst_b = 0.0
    for pt in pts:
        for ss, ss2 in (("--", "++"), ("-+", "+-")):
            d = lhs_direct(ss, pt) - lhs_direct(ss2, pt).conjugate()
            mag = float(abs(lhs_direct(ss, pt))) or 1.0
            worst_b = max(worst_b, float(abs(d)) / mag)
    say("[b] (--)=conj(++) and (-+)=conj(+-): max rel %.3e" % worst_b)
    ok_b = worst_b < THRESH

    # ---- 检查 (c)：SK 权重结构 ----
    def re_part(v):
        return (v + v.conjugate()) / 2

    worst_c = 0.0
    for pt in pts:
        sk = 4 * (-lhs_direct("++", pt) + lhs_direct("+-", pt)
                  + lhs_direct("-+", pt) - lhs_direct("--", pt))
        re = 8 * (re_part(lhs_direct("+-", pt)) - re_part(lhs_direct("++", pt)))
        d = sk - re
        mag = float(abs(sk)) or 1.0
        worst_c = max(worst_c, float(abs(d)) / mag)
    say("[c] SK sum 4*sum(-s1s2)I = 8[Re I(+-) - Re I(++)]: max rel %.3e"
        % worst_c)
    ok_c = worst_c < THRESH

    # ---- pp / pm 成员表 ----
    pp = build_pp_table()
    pm = build_pm_table()
    say("[t] pp rows %d (swap0 %d / swap1 %d); pm rows %d"
        % (len(pp), sum(1 for k in pp if k[0] == 0),
           sum(1 for k in pp if k[0] == 1), len(pm)))

    # ---- 检查 (e)：指标范围（对论文 2610–2617） ----
    ranges_ok = True
    for k in pp:
        if not (-4 <= k[1] <= -1 and -4 <= k[2] <= -1
                and 1 <= k[3] <= 3 and 1 <= k[4] <= 3 and k[5] in (0, 1)
                and k[6] in (0, 1)):
            ranges_ok = False
    for k in pm:
        if not (-3 <= k[0] <= 0 and -3 <= k[1] <= 0
                and 1 <= k[2] <= 3 and 1 <= k[3] <= 3 and k[4] in (0, 1)
                and k[5] in (0, 1)):
            ranges_ok = False
    say("[e] index ranges a in [-4,-1], b in [1,3], n in [-3,0]: %s"
        % ("OK" if ranges_ok else "VIOLATION"))

    # ---- 检查 (d)：pp 成员表回代 ----
    worst_d = 0.0
    for pt in pts:
        d = lhs_direct("++", pt) - pp_roundtrip(pt, pp)
        mag = float(abs(lhs_direct("++", pt))) or 1.0
        worst_d = max(worst_d, float(abs(d)) / mag)
    say("[d] pp member-table roundtrip vs direct: max rel %.3e" % worst_d)
    ok_d = worst_d < THRESH

    # ---- 落盘 ----
    with open(os.path.join(OUT_DIR, "pp_expansion.tsv"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("# A_{++} = sum_rows (cre+i*cim)*E1^p1*E2^p2"
                "*J^top_{a1,a2;b1,b2}(EJ1,EJ2)\n")
        f.write("# (EJ1,EJ2)=(E1,E2) if swap=0 else (E2,E1);"
                " z3=EJ1-z1-z2, z4=EJ2+z1+z2 (pp-energy-denominators)\n")
        f.write("# J^top = i^(a1+a2)*int dtau1 dtau2 (-tau1)^(a1+de)"
                "(-tau2)^(a2+de) theta(tau1-tau2)"
                " int [d^d l] e^{i z3 tau1 + i z4 tau2}/(z1^b1 z2^b2)"
                " (paper pp-ordered-integral)\n")
        f.write("swap\ta1\ta2\tb1\tb2\tp1\tp2\tcre\tcim\n")
        for k in sorted(pp):
            f.write("%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\n"
                    % (k + (pp[k][0], pp[k][1])))
    with open(os.path.join(OUT_DIR, "pm_expansion.tsv"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("# A_{+-} = sum_rows (cre+i*cim)*E1^p1*E2^p2"
                "*Gamma(n1+de)*Gamma(n2+de)*J^{(+-)}[n1,n2;b1,b2]\n")
        f.write("# J^{(+-)}[n1,n2;b1,b2] = int [d^d l]"
                " 1/(z3^(n1+de) z4^(n2+de) z1^b1 z2^b2),"
                " z3=E1+z1+z2, z4=E2+z1+z2 (baikov+-)\n")
        f.write("# Gamma-vertex phases folded into cre/cim:"
                " e^{-i pi(n1+de)/2}e^{+i pi(n2+de)/2}"
                " -> i^{-n1+n2} (de-phases cancel)\n")
        f.write("n1\tn2\tb1\tb2\tp1\tp2\tcre\tcim\n")
        for k in sorted(pm):
            f.write("%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\n"
                    % (k + (pm[k][0], pm[k][1])))

    verdict = ok_a and ok_b and ok_c and ok_d and ranges_ok
    say("[v] VERDICT: %s" % ("PASS" if verdict else "FAIL"))
    with open(os.path.join(OUT_DIR, "expand_report.txt"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("\n".join(log) + "\n")
    return 0 if verdict else 1


if __name__ == "__main__":
    sys.exit(main())
