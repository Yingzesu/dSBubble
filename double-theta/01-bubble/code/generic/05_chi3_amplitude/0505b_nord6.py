#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0505b_nord6.py —— stage 05b：词和扩阶 NORD 3→6（06 装配前置）。

任务（06 之 (a) 第一半）：
  05 之四的词和只到 NORD=3（论文印刷 f⁽¹⁾..f⁽³⁾）。数据驱动探针（tmp/tmp_nmax_probe.py）
  表明 06 装配 s₋₃..s₀ 需要词和到 n=6：行系数 ε^m 满足 k_Γ+k+n−2＝m（U 帧
  f＝ε^{−2}Σεⁿf⁽ⁿ⁾），pp 侧 max n＝4、pm 侧 max n＝6；n>6 的组合全部落在
  m≥1（超出 s₀），故 NORD=6 给出 s₋₃..s₀ 的精确值。

边界 b^{[m]}（m=2..4）的提取：论文 κ 生成函数只给到指数三项（O(ε⁴) 未列表，真 Γ
  闭式高阶含 ζ₄/ζ₅/γ_E，CPoly 基 {log2,iπ,ζ2,ζ3} 不够），故 m=2..4 走纯数值提取：
  对 b(ε)＝[W·κ(ε); (W·κ(ε))[4..10]]（kappa_acb 闭式，复 ε 可用）在半径 r 的单位根
  采样点上做 DFT，Laurent 系数 c_m＝(1/N)Σ_k b(rω^k)ω^{−mk}。混叠误差
  ~ (16r)^{m+N}：r=2⁻¹¹、N=32 时 ≤2⁻²²⁰，机器级；极点部分 c_{−2}r^{−2} 在求和
  中精确相消（模 N 错开），损失 ~r⁻²≈2²² 位、prec=300 下残留 ~1e−80。
  κ₅ 含 Γ(16ε)（负侧最近奇点 −1/16），故不用大 ε 节点拟合（节点 1/11..1/15 在
  收敛盘外，截断尾巴失控）——这是放弃 Vandermonde 拟合改用围道提取的原因。

自检（prec=300）：
  [v0] 提取 m=−2..1 层 vs 05 bvec_cpoly CPoly（cp_to_acb 求值）：逐分量
       max rel ≤1e−60（论文级数与 Γ 闭式的独立对表；实测 ~7e-66，即 A 组合
       混叠 2⁻²²⁰·h 的水平）。
  [v1a] 双组合 (r,N)＝(2⁻¹¹,32) vs (2⁻¹³,28) 提取 m=−2..4：max rel ≤1e−9
       （分母含 1e−55 绝对噪声底，零系数分量按噪声底归一；实测 ~2e-15）。
  [v1b] 新点 ε=1/256：Σ_{m=−2..16}c_mε^m vs kappa_acb 闭式，残差 ≤1e−12
       （期望为真尾巴 ~2⁻⁶⁸）。
  [v2] 机器一致性：n=1..3 层用 acb 轨道（同一链＋同一 b）重算，与 05
       wordsum.json 的 CPoly 层逐词条逐分量对表（词条级，避免层总和
       相消放大），max rel ≤1e−50。

输出（results_temp/05b_nord6_mlchi3/）：
  wordsum46.json：layers 4/5/6，每词 [uw, vw, [[re_mid_str, im_mid_str]×17]]
  （acb 中点十进制串，arb(串) 可回构）；06 装配 G 词求值输入（层 0..3 用 05
  wordsum.json 的 CPoly 精确层）。
  nord6_report.txt：全部自检记录。
退出码：0 成功；1 输入缺失；2 自检失败。
"""

import importlib.util
import json
import os
import sys
import time
from fractions import Fraction

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_TASK_ROOT = os.path.normpath(os.path.join(_SCRIPT_DIR, "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
sys.path.insert(0, _SCRIPT_DIR)

from paths import PATHS  # noqa: E402


# ::Chapter:: 一、复用件载入（05 词和机器＋04 κ 闭式）

def _load(name, fname):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(_SCRIPT_DIR, fname))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


X05 = _load("transport05", "0505_transport.py")
b04 = X05.b04

from flint import acb, arb, ctx  # noqa: E402  （沿用 05 的 flint 环境）

DELTA = X05.DELTA          # Fraction(7)
NROW = X05.NROW            # 17
NORD6 = 6

PREC = 300                  # 提取与词和全程精度（bit）
M_MAX = 16                  # 提取的最高 ε 幂（仅 [v1b] 验证用；装配只用 m≤4）
COMBO_A = (11, 32)          # (−log2 半径, 单位根数)：主提取组合
COMBO_B = (13, 28)          # 第二组合：互证


def _rpow(base_int, m):
    """(1/base_int)^m → acb（m 可负；避开 acb 的负整数幂语义）。"""
    if m >= 0:
        return acb(1) / acb(base_int ** m)
    return acb(base_int ** (-m))


def bvec_closed(ev, Wn):
    """闭式 b(ε) 17 维：u 块＝Σ_A W[i][A]·κ_A(ε)（kappa_acb，ev 可为 Fraction/acb），
    v 块＝u 块 4..10（H1）。"""
    ks = [b04.kappa_acb(A, ev, DELTA, PREC) for A in range(1, 11)]
    ctx.prec = PREC
    bu = []
    for i in range(10):
        s = acb(0)
        for A in range(10):
            w = Wn[i][A]
            if w != 0:
                s = s + X05._frac_acb(w) * ks[A]
        bu.append(s)
    return bu + list(bu[3:10])


def _roots(N):
    """N 次单位根表 [ω^k]（k=0..N−1；逐步乘累积误差 ~N ulp）。"""
    ctx.prec = PREC
    w = (acb(0, 1) * (acb(2) * acb(arb.pi()) / N)).exp()
    tab = [acb(1)]
    for k in range(1, N):
        tab.append(tab[-1] * w)
    return tab


def extract_coeffs(r_pow2, N, Wn):
    """单位根 DFT 提取 b^{[m]}（m=−2..M_MAX）：c_m＝(1/N)Σ_k b(rω^k)ω^{−mk}。

    混叠（n≡m mod N 的 c_n·r^n）：r=2⁻ʳ、N∈{28,32}、|c_n|≲16ⁿ 时
    ≤(16·2⁻ʳ)^{m+N}≤2⁻²²⁰，可忽略；极点层 c_{−2},c_{−1} 与 m≥0 层模 N 错开，
    极点项在求和中相消（损失 ~r^{−2} 位，prec=300 足够）。"""
    ctx.prec = PREC
    r = acb(1) / acb(2 ** r_pow2)
    tab = _roots(N)
    bk = [bvec_closed(r * tab[k], Wn) for k in range(N)]
    invN = acb(1) / N
    out = {}
    for m in range(-2, M_MAX + 1):
        vec = [acb(0)] * NROW
        for k in range(N):
            f = tab[(-m * k) % N] * invN
            row = bk[k]
            for j in range(NROW):
                vec[j] = vec[j] + row[j] * f
        # DFT 给出 S_m＝c_m·r^m＋混叠，须乘 r^{−m} 复标定
        fac = _rpow(2 ** r_pow2, -m)
        out[m] = [v * fac for v in vec]
    return out


def check_v0(coef, Wn, log):
    """[v0] m=−2..1 提取层 vs 05 CPoly 精确层。"""
    bs_c = X05.bvec_cpoly(Wn)
    ctx.prec = PREC
    worst = 0.0
    for m in (-2, -1, 0, 1):
        for j in range(NROW):
            a = X05.cp_to_acb(bs_c[m][j], PREC)
            mag = X05._mag(a) or 1.0
            worst = max(worst, X05._mag(a - coef[m][j]) / mag)
    log("[v0] 提取 m=−2..1 vs CPoly：max rel %.3e" % worst)
    return worst < 1e-60


def check_v1(coefA, coefB, Wn, log):
    """[v1a] 双组合互证 m=−2..4；[v1b] ε=1/256 截断残差。

    pp 行（κ₃/κ₁₀，p=0）的 m=−2,−1 真系数为 0，两组合各自返回噪声
    （~1e-70/1e-80），故分母取 max(|a|,|b|,1e-55) 作绝对噪声底。"""
    ctx.prec = PREC
    worst = 0.0
    for m in range(-2, 5):
        for j in range(NROW):
            a, b = coefA[m][j], coefB[m][j]
            mag = max(X05._mag(a), X05._mag(b), 1e-55)
            worst = max(worst, X05._mag(a - b) / mag)
    log("[v1a] 双组合 (r=2^-11,N=32) vs (r=2^-13,N=28)，m=−2..4：max rel %.3e"
        % worst)
    okA = worst < 1e-9
    bv = bvec_closed(Fraction(1, 256), Wn)
    worstB = 0.0
    for j in range(NROW):
        s = acb(0)
        for m in range(-2, M_MAX + 1):
            s = s + coefA[m][j] * _rpow(256, m)
        worstB = max(worstB, X05._mag(bv[j] - s))
    log("[v1b] ε=1/256 截断 m≤16 残差：max abs %.3e（期望 ~1e-18）" % worstB)
    return okA and worstB < 1e-12


# ::Chapter:: 二、NORD=6 理性链（Fraction 矩阵→预转 acb）

def chains6(alphabet, ker):
    """{词: 17×17 Fraction 矩阵}，长度 0..6（与 05 word_sum 的 chains 同构）。"""
    ch = {(): [[Fraction(int(i == j)) for j in range(NROW)]
               for i in range(NROW)]}
    frontier = [()]
    for _ in range(NORD6):
        frontier = [w + (a,) for w in frontier for a in alphabet]
        for w in frontier:
            ch[w] = X05._mat_mul(ker[w[0]], ch[w[1:]])
    return ch


def chain_to_acb(ch):
    """链表 {词: acb 矩阵}（Fraction→acb 每词仅一次；热循环省千万次转换）。"""
    ctx.prec = PREC
    out = {}
    for w, M in ch.items():
        out[w] = [[X05._frac_acb(cf) for cf in row] for row in M]
    return out


def _mat_vec_acb(M, v):
    """17×17 acb 矩阵 × 17 acb 向量。"""
    out = []
    for row in M:
        s = acb(0)
        for j, cf in enumerate(row):
            s = s + cf * v[j]
        out.append(s)
    return out


def ws_layers(KERN, bs_acb):
    """{n: {(u-词, v-词): [17 acb]}}，n=1..6；b 混用 CPoly 精确层（m≤1）与提取层。

    与 05 word_sum 同式：f⁽ⁿ⁾＝Σ_{j+j'≤n} G(w;u)G(w̄;v)·R̃^u···R̃^v·b^{[n−2−j−j']}
    （u 矩阵居左；这里按 (U·(V·b)) 结合，Fraction 链精确、acb 求值仅末段舍入）。"""
    U_KER = {"0": KERN["u"], "-1": KERN["1+u"],
             "1/v": KERN["1-uv"], "-1/v": KERN["1+uv"]}
    V_KER = {"0": KERN["v"], "1": KERN["1-v"], "-1": KERN["1+v"]}
    UcA = chain_to_acb(chains6(X05.U_ALPHABET, U_KER))
    VcA = chain_to_acb(chains6(X05.V_ALPHABET, V_KER))
    WS = {n: {} for n in range(1, NORD6 + 1)}
    for n in range(1, NORD6 + 1):
        for uw in UcA:
            j = len(uw)
            if j > n:
                continue
            for vw in VcA:
                jp = len(vw)
                if j + jp > n:
                    continue
                m = n - 2 - j - jp
                if m < -2:
                    continue
                tmp = _mat_vec_acb(VcA[vw], bs_acb[m])
                WS[n][(uw, vw)] = _mat_vec_acb(UcA[uw], tmp)
    return WS, len(UcA), len(VcA)


# ::Chapter:: 三、[v2] 与 05 wordsum.json CPoly 层交叉

def check_v2(WS, log):
    """n=1..3：acb 轨道 vs wordsum.json CPoly，逐词条逐分量对表。

    不做层总和（层内词条正负相消会使 |Σ| 接近零，把 acb 求和噪声
    放大成假差异；词条级才是机器一致性本身）。"""
    d = json.load(open(os.path.join(PATHS["CHI3_AMPRT"],
                                    "05_transport_mlchi3", "wordsum.json"),
                       encoding="utf-8"))
    wj = d["wordsum"]
    ctx.prec = PREC
    worst = 0.0
    for n in ("1", "2", "3"):
        jmap = {(tuple(e[0]), tuple(e[1])): e[2] for e in wj[n]}
        if set(jmap) != set(WS[int(n)]):
            log("[v2] 层 %s 词条集不一致：json %d / mine %d"
                % (n, len(jmap), len(WS[int(n)])))
            return False
        for (uw, vw), vec in WS[int(n)].items():
            comps = jmap[(uw, vw)]
            for j in range(NROW):
                cp = {tuple(mo): Fraction(vstr)
                      for mo, vstr in comps[j]}
                a = X05.cp_to_acb(cp, PREC)
                mag = X05._mag(a) or 1.0
                worst = max(worst, X05._mag(a - vec[j]) / mag)
    log("[v2] n=1..3 acb 轨道 vs CPoly 词条级：max rel %.3e" % worst)
    return worst < 1e-50


# ::Chapter:: 四、主流程

def _ser(v):
    """acb → (re 中点串, im 中点串)（arb(串) 可回构）。"""
    return str(v.real.mid()), str(v.imag.mid())


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    outdir = os.path.join(PATHS["CHI3_AMPRT"], "05b_nord6_mlchi3")
    os.makedirs(outdir, exist_ok=True)
    m_path = os.path.join(PATHS["CHI3_AMPRT"], "05_epsform_mlchi3",
                          "residues_eps.m")
    if not os.path.exists(m_path):
        print("[n6] 失败：缺 %s" % m_path)
        return 1
    t0 = time.time()
    loglines = []

    def log(s):
        loglines.append(s)
        print(s, flush=True)

    RF, XYu = X05.parse_residues_m(m_path)
    RXYm = X05.merge_xy(RF)
    KERN = X05.build_kernels(RXYm)
    log("[kern] 7 段核装配完成（residues_eps.m）")

    Wn = b04.W_numeric(7)
    t1 = time.time()
    coefA = extract_coeffs(COMBO_A[0], COMBO_A[1], Wn)
    coefB = extract_coeffs(COMBO_B[0], COMBO_B[1], Wn)
    log("[fit] 双组合 DFT 提取完成（%.1fs）" % (time.time() - t1))
    ok0 = check_v0(coefA, Wn, log)
    ok1 = check_v1(coefA, coefB, Wn, log)

    # bs_acb：m≤1 用 05 CPoly 精确层（论文级数口径），m=2..4 用提取层
    bs_c = X05.bvec_cpoly(Wn)
    ctx.prec = PREC
    bs_acb = {}
    for m in (-2, -1, 0, 1):
        bs_acb[m] = [X05.cp_to_acb(bs_c[m][j], PREC) for j in range(NROW)]
    for m in (2, 3, 4):
        bs_acb[m] = coefA[m]

    t2 = time.time()
    WS, nu, nv = ws_layers(KERN, bs_acb)
    log("[ws] NORD=6 词和：u 链 %d、v 链 %d；层项数 n=1..6: %s（%.1fs）"
        % (nu, nv, [len(WS[n]) for n in range(1, 7)], time.time() - t2))

    ok2 = check_v2(WS, log)

    # 落盘 layers 4..6
    out = {}
    for n in (4, 5, 6):
        ents = []
        for (uw, vw), vec in WS[n].items():
            comps = [list(_ser(v)) for v in vec]
            ents.append([list(uw), list(vw), comps])
        out[str(n)] = ents
    doc = {"delta": str(DELTA), "nord": NORD6, "prec": PREC,
           "u_alphabet": X05.U_ALPHABET, "v_alphabet": X05.V_ALPHABET,
           "bvec_note": ("m<=1 layers use the 05 CPoly-exact values (paper "
                          "kappa series); m=2,3,4 extracted by roots-of-"
                          "unity DFT of kappa_acb closed forms "
                          "(r=2^-11, N=32; aliasing < 2^-220)"),
           "layers": out}
    jpath = os.path.join(outdir, "wordsum46.json")
    with open(jpath, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False)
    log("[out] %s 写盘（%.1f MB）"
        % (jpath, os.path.getsize(jpath) / 1e6))

    verdict = ok0 and ok1 and ok2
    log("[v] VERDICT: %s（总时 %.1fs）"
        % ("PASS" if verdict else "FAIL", time.time() - t0))
    with open(os.path.join(outdir, "nord6_report.txt"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(loglines) + "\n")
    return 0 if verdict else 2


if __name__ == "__main__":
    sys.exit(main())
