#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0503_mixed.py —— stage 03：mixed(+−) 成员 → 双 θ 族 E 取反字典。

任务（check 管线第 3 步，E 取反路线，2026-11-25 改道）：
  把步骤 1 的 pm 成员表（A_{+−}＝Σ(cre+i·cim)·E1^p1·E2^p2·Γ(n1+δε)Γ(n2+δε)
  ·J^{(+-)}[n1,n2;b1,b2]，60 行）逐行映射为双 theta 族积分的取反能量组合：

    ΓΓ·J^{(+-)}[n1,n2;b](E1,E2) ＝ i^{n1−n2}·[ ½(K0+K1)_{a;b}(−E1,+E2)
                                    ＋ conj( ½(K0−K1)_{a;b}(E1,−E2) ) ]
    a_i＝n_i−1（与 pp 成员同批族键）；K0＝J[{a1,a2},{{b_lo,0,0},{b_hi,0,0}},{}]
    （M0M0＝J⁺），K1＝J[{a1,a2},{{b_lo,1,0},{b_hi,0,0}},{}]（M1M0＝J⁻）。

  推导链（本文件自检 (a) 逐点复验）：
  1) 论文 mixed 被积函数＝全平面纯相位 e^{i[(E1+Σz)τ1−(E2+Σz)τ2]}，无 θ；
  2) 族线 M0/M1 的 θ(Δ) 支恒为 e^{−izΔ}、θ(−Δ) 支恒为 e^{+izΔ} 取向，故
     mixed 的 Δ<0 支＝族 ½(J⁺+J⁻) 在 (−E1,E2)（顶点相位 e^{−iE1fτ1−iE2fτ2}
     下逐项相等）、Δ>0 支＝族 ½(J⁺−J⁻) 在 (E1,−E2) 的复共轭；
  3) τ 积分（论文 569–573 行）：Ñ^{(+-)}＝i^{n2−n1}·ΓΓ·J^{(+-)}（两顶点 δε
     相位相消）。该 i 幂已折入 pm 系数（ipf＝ip−n1+n2），故 pm 行→族项的
     字典系数需再乘 i^{n1−n2} 还原。
  族键与 pp 同批（a∈[−4,−1]、b∈[1,3]、b 升序＋类位归 lo 槽）→ 步骤 2 的
  108-target 约化表（co_mlchi3.tsv）全覆盖：无需新 IBP、新 DE、mixed 专用边界。

自检（python-flint acb，prec=120；判定阈 1e−20；随机有理点＋Δ=0 对角点）：
  (a) 逐键被积函数恒等：MIX(a;b) ＝ ½(F00+F10)(−E1,E2)＋conj(½(F00−F10)(E1,−E2))
      （F＝族核 (−τ)^{a+δε}z^{−b}e^{−iE1fτ1−iE2fτ2}M_{c1}(z1,Δ)M_{c2}(z2,Δ)，
      M0/M1 定义同 basis conventions §1）；
  (b) pm 成员表回代（含 i^{n1−n2} 记帐）：论文直乘被积函数
      lhs("+-") ＝ Σ 行 (cre+i·cim)·i^{n1−n2}·E 幂·MIX(a;b)；
  (c) 字典文件回读合成：lhs("+-") ＝ Σ 240 族项（mixed_family.tsv 回读，
      类位取行原序、能量 pattern／conj／系数全部按文件列）；
  (d) 键覆盖：字典全部规范键 → integral_map B 名 ⊆ co_mlchi3.tsv target 集
      （含对称零点行）——02 约化表复用保证。
输出（CHI3_AMPRT ＝ 01-bubble/code/generic/05_chi3_amplitude/results_temp/）：
  mixed_family.tsv / mixed_report.txt
环境变量：B2T_MLCHI3_TAG（02 导出/约化标签，缺省 mlchi3）。
退出码：0 成功；1 输入缺失；2 自检失败／键覆盖失败。
"""

import importlib.util
import os
import random
import re
import sys
from fractions import Fraction

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_TASK_ROOT = os.path.normpath(os.path.join(_SCRIPT_DIR, "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))

from paths import PATHS  # noqa: E402


# ::Chapter:: 复用件载入与常量

def _load_expand01():
    """载入步骤 1 脚本为模块：复用 lhs_direct（论文直乘被积函数）、随机点与
    Gauss 工具——这些机器已在 expand_report.txt 全套自检通过。"""
    spec = importlib.util.spec_from_file_location(
        "expand01",
        os.path.join(_SCRIPT_DIR, "0501_expand.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


X01 = _load_expand01()
from flint import acb  # noqa: E402  （X01 已置 ctx.prec=120）

I = acb(0, 1)
DEU = X01.DEU          # 自检数值点的 δε（δ=7、ε=1/13 探针）；字典表本身与 δε 无关
THRESH = 1e-20         # 判定阈（120 位 acb 舍入水平远低于此）

NORM = lambda s: re.sub(r"\s+", "", s)
KEY_RE = re.compile(
    r"J\[\{(-?\d+),(-?\d+)\},\{\{(-?\d+),(\d+),0\},\{(-?\d+),0,0\}\},\{\}\]")


# ::Chapter:: Gauss 有理算术（系数 (re, im)，均 Fraction）

def gau_rotate(g, k):
    """(a+bi)·i^k（k mod 4）。"""
    a, b = g
    k %= 4
    if k == 0:
        return (a, b)
    if k == 1:
        return (-b, a)
    if k == 2:
        return (-a, -b)
    return (b, -a)


def gau_str(g):
    return "%s\t%s" % (g[0], g[1])


# ::Chapter:: 输入读取

def read_pm(path):
    """pm_expansion.tsv -> [(n1,n2,b1,b2,p1,p2,cre,cim)]（60 行）。"""
    rows = []
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) >= 8 and c[0] not in ("n1", "#"):
                if c[0].startswith("#"):
                    continue
                rows.append((int(c[0]), int(c[1]), int(c[2]), int(c[3]),
                             int(c[4]), int(c[5]),
                             Fraction(c[6]), Fraction(c[7])))
    if not rows:
        raise RuntimeError("%s 无有效行" % path)
    return rows


def read_map(map_path):
    """integral_map.tsv -> (规范化 jkey -> (id, bname))（同 02_reduce 口径）。"""
    out = {}
    with open(map_path, encoding="utf-8") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 4 or c[0] == "id":
                continue
            out[NORM(c[3])] = (int(c[0]), c[1])
    return out


def read_co_targets(co_path):
    """co_mlchi3.tsv -> target B 名集合（含对称零点行）。"""
    tg = set()
    with open(co_path, encoding="utf-8") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) >= 4 and c[0] != "target":
                tg.add(c[0])
    return tg


def jkey_of(a1, a2, b1, b2, c):
    """(a,b,类位) -> 族 linesym 规范 J 键（b 升序、类位归 lo 槽、a 不动）——
    与 02_reduce.jkey_of 同款（该口径已对表 integral_map 验证）。"""
    lo, hi = sorted((b1, b2))
    return NORM("J[{%d,%d},{{%d,%d,0},{%d,0,0}},{}]" % (a1, a2, lo, c, hi))


# ::Chapter:: 字典生成：pm 行 -> 4 族项

def build_terms(rows):
    """每 pm 行 4 项：(类位 c, s1, s2, conj, 符号) 四元组固定，
    系数 = sign·½·(cre+i·cim)·i^{n1−n2}。"""
    # 四项结构：(K0,−E1,E2,不共轭,+½)、(K1,−E1,E2,不共轭,+½)、
    #           (K0,E1,−E2,共轭,+½)、(K1,E1,−E2,共轭,−½)
    SHAPE = ((0, -1, +1, 0, +1), (1, -1, +1, 0, +1),
             (0, +1, -1, 1, +1), (1, +1, -1, 1, -1))
    terms = []
    for (n1, n2, b1, b2, p1, p2, cre, cim) in rows:
        a1, a2 = n1 - 1, n2 - 1
        base = gau_rotate((cre, cim), n1 - n2)
        half = (base[0] / 2, base[1] / 2)
        for c, s1, s2, cj, sign in SHAPE:
            key = jkey_of(a1, a2, b1, b2, c)
            terms.append({
                "row": (n1, n2, b1, b2, p1, p2, cre, cim),
                "a": (a1, a2), "c": c, "s1": s1, "s2": s2, "conj": cj,
                "key": key,
                "coef": (sign * half[0], sign * half[1]),
            })
    return terms


def write_tsv(path, terms):
    """落盘 mixed_family.tsv（一行一族项，14 列；tre/tim 为系数的实虚部）。"""
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# A_{+-} = sum over rows/terms of (tre+i*tim)*E1^p1*E2^p2*VAL\n")
        fh.write("# VAL = K(key)@(s1*E1, s2*E2) if conj=0, else conj of it\n")
        fh.write("# key = J[{a1,a2},{{b_lo,c,0},{b_hi,0,0}},{}] (linesym canonical;"
                " a_i = n_i-1; c=0 -> M0M0=J+, c=1 -> M1M0=J-)\n")
        fh.write("# E-negation dictionary (integrand-level verified):\n")
        fh.write("#   Gamma(n1+de)Gamma(n2+de)*J^{(+-)}[n1,n2;b](E1,E2)\n")
        fh.write("#     = i^{n1-n2}*[ 1/2(K0+K1)(-E1,+E2)"
                " + conj(1/2(K0-K1)(E1,-E2)) ]\n")
        fh.write("#   (i^{n1-n2} = tau-integral phase 569-573, unfolded from"
                " pm_expansion cre/cim)\n")
        fh.write("# term shapes/row: (K0,-,+,0,+1/2)(K1,-,+,0,+1/2)"
                "(K0,+,-,1,+1/2)(K1,+,-,1,-1/2)\n")
        fh.write("# coefficient = sign * 1/2 * (cre+i*cim) * i^{n1-n2}\n")
        fh.write("n1\tn2\tb1\tb2\tp1\tp2\tcre\tcim\tkey\ts1\ts2\tconj\ttre\ttim\n")
        for t in terms:
            r = t["row"]
            fh.write("%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%d\t%s\n"
                     % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7],
                        t["key"], t["s1"], t["s2"], t["conj"],
                        gau_str(t["coef"])))


# ::Chapter:: 自检核：族核 / 混合核 / 论文直乘

def fa(x):
    """Fraction -> acb。"""
    return acb(x.numerator) / acb(x.denominator)


def m_val(c, z, delta):
    """M0/M1 线核在 (z, Δ) 的值：M0＝θ(Δ)e^{−izΔ}+θ(−Δ)e^{+izΔ}、
    M1＝−θ(Δ)e^{−izΔ}+θ(−Δ)e^{+izΔ}（θ(0)=½）。z/Δ 传 Fraction，
    分支判定用精确有理比较。"""
    zc = fa(z)
    if delta > 0:
        ph = (-I * zc * fa(delta)).exp()
        return ph if c == 0 else -ph
    if delta < 0:
        return (I * zc * fa(delta)).exp()
    return fa(1) if c == 0 else acb(0)


def pow_negtau(t, p):
    """(−τ)^{p+DEU}。"""
    return (fa(-t).log() * fa(Fraction(p) + DEU)).exp()


def fam_ipow(k):
    """i^k 的 acb 值（k mod 4）。"""
    return I ** (k % 4)


def fam_val(c1, a1, a2, b1, b2, e1f, e2f, pt):
    """族核被积函数（点值）：(−τ1)^{a1+δε}(−τ2)^{a2+deu}z1^{-b1}z2^{-b2}
    ·e^{−iE1fτ1−iE2fτ2}·M_{c1}(z1,Δ)·M0(z2,Δ)（类位在线 1，行原序）。"""
    d = pt["t1"] - pt["t2"]
    ph = (I * fa(-(e1f * pt["t1"] + e2f * pt["t2"]))).exp()
    return (pow_negtau(pt["t1"], a1) * pow_negtau(pt["t2"], a2)
            * fa(pt["z1"]) ** (-b1) * fa(pt["z2"]) ** (-b2) * ph
            * m_val(c1, pt["z1"], d) * m_val(0, pt["z2"], d))


def mix_val(a1, a2, b1, b2, pt):
    """论文 mixed 被积函数核（点值）：全平面纯相位
    e^{i[(E1+Σz)τ1−(E2+Σz)τ2]}，无 θ。"""
    ph = (I * fa((pt["e1"] + pt["z1"] + pt["z2"]) * pt["t1"]
                 - (pt["e2"] + pt["z1"] + pt["z2"]) * pt["t2"])).exp()
    return (pow_negtau(pt["t1"], a1) * pow_negtau(pt["t2"], a2)
            * fa(pt["z1"]) ** (-b1) * fa(pt["z2"]) ** (-b2) * ph)


# ::Chapter:: 主流程：生成 + 自检 + 落盘

def main():
    # GBK 控制台不能编码 ⊂ 等符号；统一 UTF-8 输出。
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    tag = os.environ.get("B2T_MLCHI3_TAG", "mlchi3").strip() or "mlchi3"
    chk = PATHS["CHI3_AMPRT"]
    pm_path = os.path.join(chk, "pm_expansion.tsv")
    map_path = os.path.join(chk, "02_export_%s" % tag, "integral_map.tsv")
    co_path = os.path.join(chk, "02_reduce_%s" % tag, "co_mlchi3.tsv")
    for p in (pm_path, map_path, co_path):
        if not os.path.exists(p):
            print("[mlchi-mx] 失败：缺 %s（先跑 01_expand／02_export／02_reduce）" % p)
            return 1

    rows = read_pm(pm_path)
    terms = build_terms(rows)
    log = []

    def say(s):
        log.append(s)
        print(s)

    say("[t] pm 行 %d → 族项 %d；键 %d 个（类位×2）"
        % (len(rows), len(terms), len({t["key"] for t in terms})))

    # ---- 指标范围（对论文 2610–2617 的声明）----
    rng_ok = all(-3 <= r[0] <= 0 and -3 <= r[1] <= 0
                 and 1 <= r[2] <= 3 and 1 <= r[3] <= 3
                 and r[4] in (0, 1) and r[5] in (0, 1) for r in rows)

    # ---- 自检 (a)：逐键被积函数恒等（E 取反＋区域抽取）----
    rng = random.Random(20261125)
    pts = [X01.rand_pt(rng) for _ in range(6)]
    pts += [X01.rand_pt(rng, 3) for _ in range(2)]
    for k in range(2):  # Δ=0 对角点（θ(0)=½ 口径）
        t0 = Fraction(-1200 - 400 * k, 1000)
        pts.append({"t1": t0, "t2": t0,
                    "z1": Fraction(700 + 300 * k, 1000),
                    "z2": Fraction(1900 + 100 * k, 1000),
                    "e1": Fraction(1300, 1000), "e2": Fraction(2400, 1000)})
    keys = sorted({(t["a"][0], t["a"][1], t["row"][2], t["row"][3]) for t in terms})
    worst_a = 0.0
    for (a1, a2, b1, b2) in keys:
        for pt in pts:
            lhs = mix_val(a1, a2, b1, b2, pt)
            bb = 0.5 * (fam_val(0, a1, a2, b1, b2, -pt["e1"], pt["e2"], pt)
                        + fam_val(1, a1, a2, b1, b2, -pt["e1"], pt["e2"], pt))
            aa = 0.5 * (fam_val(0, a1, a2, b1, b2, pt["e1"], -pt["e2"], pt)
                        - fam_val(1, a1, a2, b1, b2, pt["e1"], -pt["e2"], pt))
            d = lhs - (bb + aa.conjugate())
            mag = float(abs(lhs)) or 1.0
            worst_a = max(worst_a, float(abs(d)) / mag)
    say("[a] MIX = 1/2(F00+F10)(-E1,E2) + conj(1/2(F00-F10)(E1,-E2)): "
        "%d 键 × %d 点, max rel %.3e" % (len(keys), len(pts), worst_a))

    # ---- 自检 (b)：pm 成员表回代（i^{n1−n2} 记帐）----
    worst_b = 0.0
    for pt in pts:
        total = acb(0)
        for (n1, n2, b1, b2, p1, p2, cre, cim) in rows:
            cc = fa(cre) + I * fa(cim)
            ep = fa(pt["e1"]) ** p1 * fa(pt["e2"]) ** p2
            total = total + cc * ep * fam_ipow(n1 - n2) * mix_val(n1 - 1, n2 - 1, b1, b2, pt)
        d = X01.lhs_direct("+-", pt) - total
        mag = float(abs(X01.lhs_direct("+-", pt))) or 1.0
        worst_b = max(worst_b, float(abs(d)) / mag)
    say("[b] lhs(+-) = sum_rows coeff*i^{n1-n2}*E^pw*MIX: max rel %.3e" % worst_b)

    # ---- 落盘 + 自检 (c)：字典文件回读合成 ----
    tsv_path = os.path.join(chk, "mixed_family.tsv")
    write_tsv(tsv_path, terms)
    readback = []
    with open(tsv_path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            if c[0] == "n1":
                continue
            readback.append(c)
    worst_c = 0.0
    for pt in pts:
        total = acb(0)
        for c in readback:
            n1, n2, b1, b2 = int(c[0]), int(c[1]), int(c[2]), int(c[3])
            p1, p2 = int(c[4]), int(c[5])
            s1, s2, cj = int(c[9]), int(c[10]), int(c[11])
            tre, tim = Fraction(c[12]), Fraction(c[13])
            km = KEY_RE.fullmatch(c[8])
            ckey = int(km.group(4))  # 类位（lo 槽 c）
            ep = fa(pt["e1"]) ** p1 * fa(pt["e2"]) ** p2
            v = fam_val(ckey, n1 - 1, n2 - 1, b1, b2,
                        s1 * pt["e1"], s2 * pt["e2"], pt)
            if cj:
                v = v.conjugate()
            total = total + (fa(tre) + I * fa(tim)) * ep * v
        d = X01.lhs_direct("+-", pt) - total
        mag = float(abs(X01.lhs_direct("+-", pt))) or 1.0
        worst_c = max(worst_c, float(abs(d)) / mag)
    say("[c] lhs(+-) = sum mixed_family.tsv terms (file roundtrip): "
        "%d 项 × %d 点, max rel %.3e" % (len(readback), len(pts), worst_c))

    # ---- 自检 (d)：键覆盖（02 约化表复用保证）----
    jmap = read_map(map_path)
    co_targets = read_co_targets(co_path)
    keys_all = sorted({t["key"] for t in terms})
    missing_map = [k for k in keys_all if k not in jmap]
    bnames = {jmap[k][1] for k in keys_all if k in jmap}
    missing_co = sorted(bnames - co_targets)
    say("[d] 键 %d → B 名 %d；integral_map 缺 %d；co_mlchi3 缺 %d%s"
        % (len(keys_all), len(bnames), len(missing_map), len(missing_co),
           ("（首例 %s）" % missing_co[:3]) if missing_co else ""))
    ok_d = not missing_map and not missing_co

    # ---- 判定与报告 ----
    verdict = (worst_a < THRESH and worst_b < THRESH and worst_c < THRESH
               and ok_d and rng_ok)
    say("[v] VERDICT: %s" % ("PASS" if verdict else "FAIL"))
    rep = os.path.join(chk, "mixed_report.txt")
    with open(rep, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(log) + "\n")
    return 0 if verdict else 2


if __name__ == "__main__":
    sys.exit(main())
