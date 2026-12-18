#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0506_assemble.py —— stage 06：装配 S_χ³ 的
ε-Laurent、t 外推与论文 sₙ(δ=7) 对表。

任务（check_04_cde_paper_mlchi3 管线第 6 步）：
  把 01/02/03/05/05b/06c 的产物装配成论文 S_χ³（manuscript ）的
  ε-Laurent 系数并与论文对表：
    S(ε;E1,E2,p=1) = 8[Re A_{+−}(ε) − Re A_{++}(ε)]
  （SK 权重 4Σ_{σ1,σ2}(−σ1σ2)，(−−)=conj(++)、(−+)=conj(+−) 已折入，
  8＝4×2 个折入分量）。
  成员装配（0 3 两步已验证的字典）：
    A_{++} = Σ pp 行 (cre+icim)E1^p1E2^p2·J^top，J^top＝i^{a1+a2}
      ·½[K(c=0)−K(c=1)]，(EJ1,EJ2)＝(E1,E2)/swap=0、(E2,E1)/swap=1
      （01 的 pp_roundtrip：swap=1＝换元后成员 J^top(E2,E1)，键不换）；
    A_{+−} = Σ mixed 行 (tre+itim)E1^p1E2^p2·[K(key)@(−E1,+E2) if conj=0
      else conj(K(key)@(+E1,−E2))]（mixed_family.tsv 行级系数与 VAL 约定）。
  K(key)@族点@ε（05 相位记账）：
    K ＝ i^{φ_key}·Σ_i expr_i(key;ip1,ip2,1,ε)·i^{−phU_i}·f_i(ε;u,v)
    φ_key＝manifest integralPhaseRules[flatId]（J[id]＝I^φ·Kira[id]）；
    expr＝co_mlchi3.tsv 有理函数（静态解析成 (ip1,ip2,dsc3,ep) 单项式
    表，逐点代入后按 ε Horner 求值）；f_i＝ε^{−2}Σ_{n=0}^{6}εⁿf_i^{(n)}
    （wordsum 0..3 CPoly＋wordsum46 4..6），f_i^{(n)}＝Σ条目
    comps_i·G_U(uw;u)·G_V(vw;v)（06c 快速求值器：cln 嵌套和 digits=60、
    |u|≥1 走 Chen 拆分装配；GiNaC 06b 已作交叉验证 oracle）。
    f_i^{(n)} 的 V 槽（主积分 11..17）另施加 H1 边界拷贝修正（σ-对称性
    根因，n=2,3 层＝Δ⁽⁰⁾ 常数＋L1(点)＋Δ⁽¹⁾；corr_init 装配前提取）。
  四个族点（e1f,e2f）→ ip＝i·e_f、(u,v)＝(e2f/e1f,−p/e2f)（05 [c4]
  字母对应：1−uv∝p−E1、1−v∝p−E2）：
    P1＝pp swap0 (−E1,−E2)；P2＝pp swap1 (−E2,−E1)；
    P3＝mixed conj0 (−E1,+E2)；P4＝mixed conj1 (+E1,−E2)。
  P3 型点（v<0）u 侧取 −iπ 叶（对 06c 输出作共轭）：+i0 处方由
    P4→Q− σ 闭合钉 e2f＝+i0；E1>E2 ⇒ u_P3 虚部 ∝−(s1E2+E1)δ<0
    （与 e1f 符号无关）＝u 词在 −iπ 页，v_P3 从上方＝主值页正确。
    n≤1 层只含空词（叶无关，s₋₃/s₋₂ 精确即证），修正只作用于 n≥2
    层＝旧 s₋₁/s₀ t 无关偏差（+80.2/+1978）的根因（tmp/dbg_p3d.py：
    单叶翻转后 P3→Q+ σ 闭合 1.7e−65/1.5e−63；tmp/dbg_p3e.py：单 t
    装配 s₋₁/s₀ 归位论文邻域、s₋₃/s₋₂ 不变）。
  轨迹（自设计）：E1＝1/(1−2t)、E2＝1/(1−t)、p＝1，t→0 时 E1,E2→1＝
  论文两点函数点（该点 p^{3−2(1+δ)ε}＝1，sₙ(δ) 直接对表）。外推基
  {t^j, j≤13}（14 基 × 42 点 LSQ，无 log t 项：[f] s₋₃(t) 精确有理＝
  解析无 log；纯 Taylor 拟合残差 ~1e−24、J 扫描收敛、双网格一致）。
  J＝13：截尾模型 Taylor 比 2t₀＝1/16（最近奇点 t＝1/2 的 E-极点），
  实测 J 扫描 A s₀ rel J6 6.2e−12→J8 1.5e−15→J10 2.5e−19→J13
  3.6e−25（E³ 项系数 16/(9δ²) 封闭核对吻合；A rel 2.7e−23..3.6e−25、
  B 9.9e−21..1.3e−22）。旧 42 维 log 基方阵（42 基＝42 点插值）严重
  病态：float SVD 17/42 个 σ<1e−16、谱跨 ~18 阶，正规方程放大输入球
  半径并令晚列主元被半径支配、中点被零空间垃圾污染（2026-11-27 失败跑
  s₋₁/s₀ 中点 rel 4.8e−3/2.9e3、球 3.6e3/2.4e10；纯中点离线复刻干净＝
  真实输入球是致因，真实球 5e-83→8e-63、×~5e6/阶、旧放大 ~1e72（T8 复现指纹）；取证 tmp/audit_extrap.py、
  audit_extrap_t7.py，报告 report/01-06外推球半径放大审计-20261127.md）。
  14 维 LSQ 过定（κ_Phi~1.5e10、A 半径 ~1e−130≪主元）放大受控，
  prec 266..700 全稳定、真实输入 s₀ 球 ~9e−50（tmp/audit_extrap_t8.py）。
  ε-圆 DFT（05b 惯例）：F(ε)＝A_{+−}−A_{++}；conj=1 行按共轭解析延拓＝
  conj(K@P4@ε_{−k mod N})（反射指标取值——conj(K(ε_k)) 是非全纯量、
  会把 DFT 桶错位）；c_m＝(1/N)Σ_k F(rω^k)ω^{−mk}/r^m；组合 A＝
  (2^{−11},32)、组合 B＝(2^{−13},28)，若 co 分母根 Cauchy 下界更近则
  收紧半径；sₙ(t)＝8·Re(c_n)，n＝−3..0；内置 c₋₄..c₋₆≈0 检查。
  对表（论文目标）：
    (f) s₋₃(t) vs 论文 general-E leading（manuscript p＝1）：
        −[16E1³E2³/(9δ²)＋8(E1³＋E2³)/(9δ(1+δ))]（精确有理，逐 t）；
    (h) t 外推（两组独立几何 t 网格 ρ=8/9：A＝2^−5·ρ^i、B＝A×3/2，
        i=0..41，最深≈2.5e−4＝旧 9/14 网格同深度；42 点 LSQ 14 基）
        → sₙ(0) vs 论文 sₙ(δ)（manuscript ）δ＝7，rel ≤ 1e−10。
自检：
    (a) pp 成员被积函数级：01 的 lhs_direct("++") vs Σ 行
        i^{a1+a2}·fam_val(0,…,−EJ1,−EJ2,pt')（换元支 pt'＝t1↔t2；验证
        ½[K0−K1] 结构＝θ(Δ) 支抽取、族点指派、i 幂归一）；
    (d) c₋₄,c₋₅,c₋₆≈0；双半径 A/B 交叉复核；两网格外推互差。
输出（CHI3_AMPRT/06_assemble/）：assemble_report.txt
"""
import importlib.util
import json
import os
import random
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
_TASK_ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import PATHS  # noqa: E402


def _load_mod(name, fn):
    """按文件名加载同目录模块（文件名含非法标识符字符）。"""
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


X01 = _load_mod("X01", "0501_expand.py")
X03 = _load_mod("X03", "0503_mixed.py")
X06c = _load_mod("X06c", "0508_fast_gpl.py")

from flint import acb, arb, ctx  # noqa: E402

# 01/03 模块级已把 ctx.prec 置 120；本步全部算术改按 440 位
# （＞06c 词值 ~69 位十进制的 6 倍；06c 解析自设 232 位，其 evaluate
#  返回后须恢复 440，装配/外推全链在此精度下无累计损失）。
ctx.prec = 440

I = acb(0, 1)
DELTA = 7
PIDS = ("P1", "P2", "P3", "P4")
M_MIN, M_MAX = -6, 8        # DFT 提取的 Laurent 指标；−3..0 对表，−4..−6 查零
COMBO_A = (11, 32)          # (−log2 r, N)：主组合（05b 同款）
COMBO_B = (13, 28)          # 第二组合：双半径互证
CHECK_A_REL = 1e-30         # (a) 被积函数恒等阈
S3_EXACT_REL = 1e-30        # (f) s₋₃(t) 精确有理对表阈
ZERO_REL = 1e-20            # (d) c₋₄..c₋₆、双半径互差阈
PAPER_REL = 1e-10           # (h) 论文 sₙ 对表阈（论文口径）
LOG2 = acb(2).log()
PI = acb.pi()
PI_SQ = PI * PI
ZETA2 = PI_SQ / 6
ZETA3 = acb(3).zeta()

RT = PATHS["CHI3_AMPRT"]
EXP = os.path.join(RT, "02_export_mlchi3")
RED = os.path.join(RT, "02_reduce_mlchi3")
TRN = os.path.join(RT, "05_transport_mlchi3")
NRD = os.path.join(RT, "05b_nord6_mlchi3")
OUT = os.path.join(RT, "06_assemble")


def fa(fr):
    """Fraction → acb（acb(Fraction) 不支持，num/den 显式除）。"""
    if isinstance(fr, Fraction):
        return acb(fr.numerator) / acb(fr.denominator)
    return acb(fr)


def ar(fr):
    """Fraction → arb。"""
    if isinstance(fr, Fraction):
        return arb(fr.numerator) / arb(fr.denominator)
    return arb(fr)


def ipow(n):
    """i^n（n mod 4）。"""
    return I ** (n % 4)


def jkey(a1, a2, b1, b2, c):
    """(a,b,类位) → linesym 规范族键（b 排序、类位在 lo 槽；02/03 同款）。"""
    lo, hi = (b1, b2) if b1 <= b2 else (b2, b1)
    return "J[{%d,%d},{{%d,%d,0},{%d,0,0}},{}]" % (a1, a2, lo, c, hi)


# ::Chapter:: CO 表达式静态解析


_TOK_RE = re.compile(r"\s*(\(|\)|\+|-|\*|/|\^|\d+(?:/\d+)?|"
                     r"(?:ip1|ip2|dsc3|ep))")


def tokenize(s):
    """分词：括号/运算符/有理数/变量名。数字内部的 / 属于有理数本体。"""
    toks, i = [], 0
    while i < len(s):
        if s[i].isspace():
            i += 1
            continue
        m = _TOK_RE.match(s, i)
        if not m:
            raise ValueError("bad token at %r" % s[i:i + 12])
        toks.append(m.group(1))
        i = m.end()
    return toks


def _split_top(toks):
    """在深度 0 的唯一 '/' 处切分（分子、分母 token 流）。"""
    depth, cut = 0, None
    for i, t in enumerate(toks):
        if t == "(":
            depth += 1
        elif t == ")":
            depth -= 1
        elif t == "/" and depth == 0:
            if cut is not None:
                raise ValueError("多个顶层除号")
            cut = i
    if cut is None:
        raise ValueError("无顶层除号")
    return toks[:cut], toks[cut + 1:]


class MonoParser(object):
    """递归下降解析；值为单项式表 dict {(ep幂,ip1幂,ip2幂,dsc3幂): Fraction}。

    dsc3 的值恒为 1，解析后由 eval_point 折入常数。变量幂只支持非负整数。
    """

    VARS = {"ep": (1, 0, 0, 0), "ip1": (0, 1, 0, 0),
            "ip2": (0, 0, 1, 0), "dsc3": (0, 0, 0, 1)}

    def __init__(self, toks):
        self.t = toks
        self.i = 0

    def peek(self):
        return self.t[self.i] if self.i < len(self.t) else None

    def take(self):
        tok = self.peek()
        self.i += 1
        return tok

    def parse(self):
        v = self.poly()
        if self.i != len(self.t):
            raise ValueError("尾部多余 token: %s" % self.t[self.i:])
        return v

    def poly(self):
        neg = False
        while self.peek() in ("+", "-"):
            neg = (self.take() == "-") != neg
        v = self.term()
        if neg:
            v = {k: -c for k, c in v.items()}
        while self.peek() in ("+", "-"):
            op = self.take()
            w = self.term()
            for k, c in w.items():
                v[k] = v.get(k, Fraction(0)) + (c if op == "+" else -c)
        return {k: c for k, c in v.items() if c != 0}

    def term(self):
        v = self.factor()
        while self.peek() == "*":
            self.take()
            v = m_mul(v, self.factor())
        return v

    def factor(self):
        tok = self.peek()
        if tok == "(":
            self.take()
            v = self.poly()
            if self.take() != ")":
                raise ValueError("缺右括号")
            if self.peek() == "^":
                self.take()
                v = m_powi(v, int(self.take()))
            return v
        if tok == "-":
            self.take()
            return {k: -c for k, c in self.factor().items()}
        if tok is not None and tok[0].isdigit():
            self.take()
            fr = Fraction(tok)
            if self.peek() == "^":
                self.take()
                fr = fr ** int(self.take())
            return {(0, 0, 0, 0): fr}
        if tok in self.VARS:
            self.take()
            base = {self.VARS[tok]: Fraction(1)}
            if self.peek() == "^":
                self.take()
                return m_powi(base, int(self.take()))
            return base
        raise ValueError("意外 token %r" % tok)


def m_mul(a, b):
    r = {}
    for ka, ca in a.items():
        for kb, cb in b.items():
            k = (ka[0] + kb[0], ka[1] + kb[1], ka[2] + kb[2], ka[3] + kb[3])
            r[k] = r.get(k, Fraction(0)) + ca * cb
    return {k: c for k, c in r.items() if c != 0}


def m_powi(a, n):
    r = {(0, 0, 0, 0): Fraction(1)}
    for _ in range(n):
        r = m_mul(r, a)
    return r


def eval_point(mono, ip1, ip2, dsc3):
    """单项式表逐点代入 → 按 ep 幂升序的 acb 系数表。"""
    # ip 幂表（比最大幂多一档，含 0 幂＝1）
    amax = max((k[1] for k in mono), default=0)
    bmax = max((k[2] for k in mono), default=0)
    cmax = max((k[3] for k in mono), default=0)
    ip1p = [acb(1)] * (amax + 1)
    ip2p = [acb(1)] * (bmax + 1)
    dsc3p = [acb(1)] * (cmax + 1)
    for a in range(1, amax + 1):
        ip1p[a] = ip1p[a - 1] * ip1
    for b in range(1, bmax + 1):
        ip2p[b] = ip2p[b - 1] * ip2
    for c in range(1, cmax + 1):
        dsc3p[c] = dsc3p[c - 1] * dsc3
    emax = max(k[0] for k in mono)
    coefs = [acb(0)] * (emax + 1)
    for (e, a, b, c), fr in mono.items():
        coefs[e] = coefs[e] + fa(fr) * ip1p[a] * ip2p[b] * dsc3p[c]
    return coefs


def horner(coefs, x):
    """升幂系数表在 x 处的 Horner 值。"""
    v = acb(0)
    for c in reversed(coefs):
        v = v * x + c
    return v


def cauchy_bound(coefs):
    """非零根最小模的下界：剥去 ep^m 首零后 |a0|/(|a0|+max|a_i|)。

    复系数同样成立（|Σa_i z^i| ≤ max|a_i|·|z|/(1−|z|) 反证）。
    """
    j = 0
    n = len(coefs)
    while j < n and coefs[j] == 0:
        j += 1
    if j >= n:
        return None
    rest = coefs[j:]
    a0 = rest[0].abs_upper()
    if a0 == 0:
        return None
    mx = max((c.abs_upper() for c in rest[1:]), default=arb(0))
    return a0 / (a0 + mx)


# ::Chapter:: 输入装载


def load_tables():
    """读全部输入表并静态解析 CO 表达式（只解析需要的 72 键）。

    返回 dict：pp/mx 行、phU、idof、phase、rows＝[(key,midx,num,den)]、
    phkey＝键→i^{φ}。
    """
    pp_rows = []
    with open(os.path.join(RT, "pp_expansion.tsv"), encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("swap"):
                continue
            p = line.rstrip("\n").split("\t")
            a1, a2, b1, b2 = int(p[1]), int(p[2]), int(p[3]), int(p[4])
            pp_rows.append({
                "swap": int(p[0]), "p1": int(p[5]), "p2": int(p[6]),
                "coef": fa(Fraction(p[7])) + I * fa(Fraction(p[8])),
                "key0": jkey(a1, a2, b1, b2, 0), "key1": jkey(a1, a2, b1, b2, 1),
                "ia": ipow(a1 + a2), "pid": "P1" if int(p[0]) == 0 else "P2"})
    mx_rows = []
    with open(os.path.join(RT, "mixed_family.tsv"), encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("n1"):
                continue
            p = line.rstrip("\n").split("\t")
            s1, s2, conj = int(p[9]), int(p[10]), int(p[11])
            if conj == 0:
                assert (s1, s2) == (-1, 1)
            else:
                assert (s1, s2) == (1, -1)
            mx_rows.append({
                "key": p[8].replace(" ", ""), "p1": int(p[4]), "p2": int(p[5]),
                "coef": fa(Fraction(p[12])) + I * fa(Fraction(p[13])),
                "pid": "P3" if conj == 0 else "P4"})
    phU = {}
    with open(os.path.join(EXP, "u_map.tsv"), encoding="utf-8") as f:
        next(f)
        for i, line in enumerate(f, 1):
            phU[i] = int(line.split("\t")[1])
    idof = {}
    with open(os.path.join(EXP, "integral_map.tsv"), encoding="utf-8") as f:
        for line in f:
            q = line.rstrip("\n").split("\t")
            if len(q) >= 4:
                idof[q[3].replace(" ", "")] = int(q[0])
    phase = {}
    with open(os.path.join(EXP, "dsibp-export-manifest.wl"),
              encoding="utf-8") as f:
        txt = f.read()
    m = re.search(r'"integralPhaseRules"\s*->\s*\{', txt)
    if not m:
        raise RuntimeError("manifest 无 integralPhaseRules")
    i0 = txt.find("{", m.start())
    depth, i = 0, i0
    while True:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        if depth == 0:
            break
        i += 1
    for mm in re.finditer(r"(\d+)\s*->\s*(\d+)", txt[i0:i + 1]):
        phase[int(mm.group(1))] = int(mm.group(2))
    # 需要的键集合 → 只解析这些键的 CO 行
    need = set()
    for r in pp_rows:
        need |= {r["key0"], r["key1"]}
    for r in mx_rows:
        need.add(r["key"])
    miss = need - set(idof)
    if miss:
        raise RuntimeError("integral_map 缺键: %s" % sorted(miss)[:3])
    rows = []
    seen_key = set()
    with open(os.path.join(RED, "co_mlchi3.tsv"), encoding="utf-8") as f:
        next(f)
        for line in f:
            q = line.rstrip("\n").split("\t")
            if len(q) < 4:
                continue
            expr = q[3].strip()
            midx = int(q[2])
            if midx == 0 or expr == "0":
                continue
            key = None
            for k, v in idof.items():
                if v == int(q[1]):
                    key = k
                    break
            if key not in need:
                continue
            num_t, den_t = _split_top(tokenize(expr))
            rows.append((key, midx, MonoParser(num_t).parse(),
                         MonoParser(den_t).parse()))
            seen_key.add(key)
    miss = need - seen_key
    if miss:
        raise RuntimeError("CO 表缺键: %s" % sorted(miss)[:3])
    phkey = {k: ipow(phase[idof[k]]) for k in need}
    return {"pp": pp_rows, "mx": mx_rows, "phU": phU, "idof": idof,
            "phase": phase, "rows": rows, "phkey": phkey}


def load_words():
    """词和两层文件 → 预解析层 [(n, [(uw 元组, vw 元组, [acb×17])])]。

    层 0..3 的 comps 是 CPoly 项表（基 {log2, iπ, ζ2, ζ3} 幂 × 有理）；
    层 4..6 是 arb 区间串对。装载期一次性转成 acb（440 位）。
    """
    with open(os.path.join(TRN, "wordsum.json"), encoding="utf-8") as f:
        ws = json.load(f)["wordsum"]
    with open(os.path.join(NRD, "wordsum46.json"), encoding="utf-8") as f:
        ws46 = json.load(f)["layers"]
    layers = []
    for k in sorted(ws, key=int):
        entries = []
        for uw, vw, comps in ws[k]:
            vals = [cpoly_val(c) if c else acb(0) for c in comps]
            entries.append((tuple(uw), tuple(vw), vals))
        layers.append((int(k), entries))
    for k in sorted(ws46, key=int):
        entries = []
        for uw, vw, comps in ws46[k]:
            vals = [arb_pair(c) if len(c) == 2 else acb(0) for c in comps]
            entries.append((tuple(uw), tuple(vw), vals))
        layers.append((int(k), entries))
    return layers


_CSTR_CACHE = {}


def cpoly_val(terms):
    """CPoly 项表 [[[log2,iπ,ζ2,ζ3 幂, 有理串], ...] → acb（幂组合缓存）。"""
    out = acb(0)
    for pw, rat in terms:
        key = tuple(pw)
        c = _CSTR_CACHE.get(key)
        if c is None:
            c = LOG2 ** pw[0] * (I * PI) ** pw[1] * ZETA2 ** pw[2] \
                * ZETA3 ** pw[3]
            _CSTR_CACHE[key] = c
        out = out + c * fa(Fraction(rat))
    return out


def arb_pair(pair):
    """wordsum46 的 [re_str, im_str] → acb（区间串直接解析）。"""
    return acb(arb(pair[0]), arb(pair[1]))


# ::Chapter:: 轨迹与四族点


def trajectory(t):
    """t → (E1, E2, 四族点 (ip1, ip2, u, v))。

    E1＝1/(1−2t)、E2＝1/(1−t)、p＝1；族点 (e1f,e2f) → ip＝i·e_f、
    (u,v)＝(e2f/e1f, −1/e2f)。
    """
    E1 = Fraction(1) / (1 - 2 * t)
    E2 = Fraction(1) / (1 - t)
    iE1, iE2 = I * fa(E1), I * fa(E2)
    pts = {
        "P1": (-iE1, -iE2, Fraction(E2, E1), Fraction(1, E2)),
        "P2": (-iE2, -iE1, Fraction(E1, E2), Fraction(1, E1)),
        "P3": (-iE1, iE2, Fraction(-E2, E1), Fraction(-1, E2)),
        "P4": (iE1, -iE2, Fraction(-E2, E1), Fraction(1, E2)),
    }
    return E1, E2, pts


# ::Chapter:: f_i 词和收缩


def contract_layers(gvals, layers):
    """一点的 f_i^{(n)}：Σ条目 comps_i·G_U(uw;u)·G_V(vw;v) → [n][i] 表。"""
    fn = [[acb(0)] * 17 for _ in range(7)]
    for n, entries in layers:
        for uw, vw, vals in entries:
            base = gvals["U"][X06c.WORD_ID_U[uw]] \
                * gvals["V"][X06c.WORD_ID_V[vw]]
            for i, v in enumerate(vals):
                if v != 0:
                    fn[n][i] = fn[n][i] + v * base
    return fn


# ::Chapter:: H1 边界拷贝修正（σ-对称性）


_SIG_T = Fraction(1, 32)      # Δ⁽¹⁾ 提取参考 t（P1→P2，无单值结构）
# Δ⁽⁰⁾＝bs[0] 的 H1 拷贝误差（V 主积分 11..17 槽）；实测精确
# ＝(δ², 2δ, 0, 0, 0, δ², 0)·π²/3，δ＝7 → (49,14,0,0,0,49,0)
DELTA0 = [fa(Fraction(49, 3)) * PI_SQ, fa(Fraction(14, 3)) * PI_SQ,
          acb(0), acb(0), acb(0), fa(Fraction(49, 3)) * PI_SQ, acb(0)]
_CORR = None                  # (cU, cV, Δ⁽¹⁾)；corr_init 构建后装配启用


def _build_c():
    """[ℓ=1 单字核 H1 行]·Δ⁽⁰⁾ → {字母: [acb×7]}（u 侧、v 侧）。

    复用 05 的 05_epsform 段核；字母键与 06c 单字母词键一致。
    """
    T = _load_mod("T05", "0505_transport.py")
    RF, _ = T.parse_residues_m(os.path.join(
        RT, "05_epsform_mlchi3", "residues_eps.m"))
    KERN = T.build_kernels(T.merge_xy(RF))
    UK = {"0": KERN["u"], "-1": KERN["1+u"],
          "1/v": KERN["1-uv"], "-1/v": KERN["1+uv"]}
    VK = {"0": KERN["v"], "1": KERN["1-v"], "-1": KERN["1+v"]}

    def dotH1(row):
        out = acb(0)
        for j in range(7):
            if row[10 + j] != 0:
                out = out + fa(Fraction(row[10 + j])) * DELTA0[j]
        return out

    cU = {a: [dotH1(m[i]) for i in range(10, 17)] for a, m in UK.items()}
    cV = {a: [dotH1(m[i]) for i in range(10, 17)] for a, m in VK.items()}
    return cU, cV


def _l1_corr(gv, cU, cV):
    """一点的 [ℓ=1]·Δ⁽⁰⁾ 修正向量（V 主积分 11..17 槽）。"""
    out = [acb(0)] * 7
    for a, cs in cU.items():
        g = gv["U"][X06c.WORD_ID_U[(a,)]]
        if g == 0:
            continue
        for k in range(7):
            if cs[k] != 0:
                out[k] = out[k] + cs[k] * g
    for b, cs in cV.items():
        g = gv["V"][X06c.WORD_ID_V[(b,)]]
        if g == 0:
            continue
        for k in range(7):
            if cs[k] != 0:
                out[k] = out[k] + cs[k] * g
    return out


def corr_init(layers, say):
    """构建 σ-对称性修正常数并提取 Δ⁽¹⁾（main 装配前调用一次）。

    根因（已证）：05 的 bvec_cpoly 把 V 主积分（11..17）边界按 H1 行
    拷贝 u 块 4..10 在基点 (0,0) 的值，真值＝u 块在 σ 像基点 (∞,0) 的
    正则化值。误差仅经 m=0,1 边界进入：n=2 层 V 槽误差＝纯常数 Δ⁽⁰⁾
    （点、t 无关）；n=3 层＝L1(点)＋常数 Δ⁽¹⁾；n≤1 层＝0（s₋₂ 精确
    即证）。段核本身完全 σ-共轭、wordsum 引擎两块统一，故修正在 fn
    层逐点施加即可。证据链：tmp/dbg_kern.py（全 P 关系 0/2023）、
    tmp/dbg_fix.py（4 组 t/点组合 [n3 差−L1]−Δ⁽¹⁾ 残差 ~1e-64）。
    """
    global _CORR
    say("[sig] 构建单字核 H1 行×Δ⁽⁰⁾ ...")
    cU, cV = _build_c()
    say("[sig] 参考点 t=%s P1/P2 06c 求值（提取 Δ⁽¹⁾）..." % _SIG_T)
    _, _, pts = trajectory(_SIG_T)
    ev = [("d0P1", pts["P1"][2], pts["P1"][3]),
          ("d0P2", pts["P2"][2], pts["P2"][3])]
    gc = X06c.evaluate(ev, digits=60)
    ctx.prec = 440    # 06c 解析自设 ~266 位，恢复装配精度
    fna = contract_layers(gc["d0P1"], layers)
    fnb = contract_layers(gc["d0P2"], layers)
    d2 = [fna[2][10 + k] - fnb[2][3 + k] for k in range(7)]
    d3 = [fna[3][10 + k] - fnb[3][3 + k] for k in range(7)]
    l1 = _l1_corr(gc["d0P1"], cU, cV)
    delta1 = [d3[k] - l1[k] for k in range(7)]
    say("[sig] n2 层差−Δ⁽⁰⁾ 残差 max %.3e" % float(
        max(abs(d2[k] - DELTA0[k]) for k in range(7))))
    say("[sig] Δ⁽¹⁾ = [%s]" % ", ".join(x.str(10) for x in delta1))
    _CORR = (cU, cV, delta1)


def _apply_h1_fix(fns, gvals4):
    """对每族点 V 槽（i=10..16）施加 n=2,3 层边界拷贝修正。"""
    if _CORR is None:
        raise RuntimeError("corr_init 未调用，H1 修正未构建")
    cU, cV, delta1 = _CORR
    for pid in PIDS:
        fn = fns[pid]
        l1 = _l1_corr(gvals4[pid], cU, cV)
        for k in range(7):
            fn[2][10 + k] = fn[2][10 + k] - DELTA0[k]
            fn[3][10 + k] = fn[3][10 + k] - l1[k] - delta1[k]


# ::Chapter:: 装配与 ε-圆 DFT


def assemble_t(t, gvals4, tab, layers):
    """单 t：收缩 f、逐点编译 CO、装配 F(ε_k) 并做两组 DFT。

    返回 {"E1","E2","sA","sB":{m: sₙ(t)},"rA","rB","rho"}。
    """
    E1, E2, pts = trajectory(t)
    fns = {pid: contract_layers(gvals4[pid], layers) for pid in PIDS}
    _apply_h1_fix(fns, gvals4)
    rows = tab["rows"]
    phkey = tab["phkey"]
    iumph = {m: ipow(-tab["phU"][m]) for m in tab["phU"]}
    # 逐族点编译分子/分母系数表＋分母根下界
    numc, denc, rho = {}, {}, None
    for pid in PIDS:
        ip1, ip2 = pts[pid][0], pts[pid][1]
        numc[pid] = []
        denc[pid] = []
        for key, midx, num, den in rows:
            numc[pid].append(eval_point(num, ip1, ip2, acb(1)))
            dc = eval_point(den, ip1, ip2, acb(1))
            denc[pid].append(dc)
            b = cauchy_bound(dc)
            if b is not None and (rho is None or b < rho):
                rho = b
    E1v, E2v = fa(E1), fa(E2)
    out = {"E1": E1, "E2": E2, "rho": rho}
    for tag, (neglog2r, N) in (("A", COMBO_A), ("B", COMBO_B)):
        r = Fraction(2) ** (-neglog2r)
        # 半径保护：4r 须低于分母非零根模的下界，否则收紧
        if rho is not None:
            for _ in range(6):
                if rho > ar(r) * 4:
                    break
                r = r / 4
        w = [(I * (PI * 2 / N)).exp() ** k for k in range(N)]
        ek = [fa(r) * w[k] for k in range(N)]
        kval = {}
        for pid in PIDS:
            fn = fns[pid]
            nr, dr = numc[pid], denc[pid]
            for k in range(N):
                x = ek[k]
                fv = [acb(0)] * 18
                for i in range(1, 18):
                    acc = acb(0)
                    for n in range(7):
                        if fn[n][i - 1] != 0:
                            acc = acc + fn[n][i - 1] * x ** n
                    fv[i] = acc / (x * x)
                acc_by_key = {}
                for ri, (key, midx, _num, _den) in enumerate(rows):
                    val = (horner(nr[ri], x) / horner(dr[ri], x)) \
                        * iumph[midx] * fv[midx]
                    acc = acc_by_key.get(key)
                    acc_by_key[key] = val if acc is None else acc + val
                for key, acc in acc_by_key.items():
                    kval[(pid, k, key)] = phkey[key] * acc
        # F(ε_k)＝A_{+−}−A_{++}；conj=1 行反射指标取共轭
        F = []
        for k in range(N):
            tot = acb(0)
            for row in tab["mx"]:
                if row["pid"] == "P3":
                    tot = tot + row["coef"] * (E1v ** row["p1"]) \
                        * (E2v ** row["p2"]) * kval[("P3", k, row["key"])]
            for row in tab["mx"]:
                if row["pid"] == "P4":
                    tot = tot + row["coef"] * (E1v ** row["p1"]) \
                        * (E2v ** row["p2"]) \
                        * kval[("P4", (N - k) % N, row["key"])].conjugate()
            for row in tab["pp"]:
                kk = kval[(row["pid"], k, row["key0"])] \
                    - kval[(row["pid"], k, row["key1"])]
                tot = tot - row["coef"] * (E1v ** row["p1"]) \
                    * (E2v ** row["p2"]) * row["ia"] * kk / 2
            F.append(tot)
        # DFT 提取 Laurent 系数
        sm = {}
        for m in range(M_MIN, M_MAX + 1):
            s = acb(0)
            for k in range(N):
                s = s + F[k] * w[(-m * k) % N]
            cm = s / N
            if m >= 0:
                sm[m] = cm / fa(r ** m)
            else:
                sm[m] = cm * fa(r ** (-m))
        out["s" + tag] = {m: acb(8 * sm[m].real) for m in range(-6, 1)}
        out["r" + tag] = r
    return out


# ::Chapter:: t 外推与论文目标


def extrapolate(tvals, svals, J=13):
    """纯 Taylor 基 {t^j, j≤J} 的 42 点 LSQ → s(0)。

    无 log t 项：[f] s₋₃(t) 精确有理；纯 Taylor 拟合残差 ~1e−24、
    J 扫描收敛（A s₀ J6 6.2e−12→J13 3.6e−25）、双网格一致。旧 42 维
    log 基方阵严重病态（float SVD 17/42 σ<1e−16、谱跨 ~18 阶）：正规
    方程放大输入球半径、晚列主元被半径支配后中点被零空间垃圾污染
    （失败跑 s₋₁/s₀ 中点 rel 4.8e−3/2.9e3、球 3.6e3/2.4e10；纯中点
    离线复刻干净＝真实输入球是致因，真实球 5e-83→8e-63、旧放大 ~1e72（T8 复现指纹）。
    14 维过定（κ_Phi~1.5e10、A 半径 ~1e−130≪主元）放大受控，prec
    266..700 全稳定。取证 tmp/audit_extrap.py、audit_extrap_t7.py；
    报告 report/01-06外推球半径放大审计-20261127.md。返回 (s0, 最大残差)。
    """
    basis = []
    for t in tvals:
        tv = fa(t)
        basis.append([tv ** j for j in range(J + 1)])
    nb = len(basis[0])
    if len(basis) < nb:
        raise RuntimeError("外推：点数 %d < 基数 %d" % (len(basis), nb))
    # 列均衡：高 j 列幅 ~ (1/32)^j；除以列内最大幅元素（acb 精确除）
    for i in range(nb):
        row0 = max((row[i] for row in basis), key=abs)
        if float(abs(row0)) > 0:
            for row in basis:
                row[i] = row[i] / row0
    A = [[acb(0)] * nb for _ in range(nb)]
    b = [acb(0)] * nb
    for row, s in zip(basis, svals):
        for i in range(nb):
            b[i] = b[i] + row[i] * s
            for j in range(nb):
                A[i][j] = A[i][j] + row[i] * row[j]
    x = solve_lin(A, b)
    resid = max(abs(sum(r[i] * x[i] for i in range(nb)) - s)
                for r, s in zip(basis, svals))
    return x[0], resid


def solve_lin(A, b):
    """小型 acb 线性解（部分主元高斯消元）。"""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: float(abs(M[r][c])))
        if float(abs(M[piv][c])) == 0:
            raise RuntimeError("奇异方程组")
        M[c], M[piv] = M[piv], M[c]
        d = M[c][c]
        M[c] = [v / d for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * bb for a, bb in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def paper_s3_exact(E1, E2):
    """论文 general-E leading（manuscript ）δ＝7 的精确有理值。"""
    d = Fraction(DELTA)
    return -(Fraction(16) * E1 ** 3 * E2 ** 3 / (9 * d * d)
             + Fraction(8) * (E1 ** 3 + E2 ** 3) / (9 * d * (1 + d)))


def paper_sn():
    """论文 sₙ(δ)（manuscript ）δ＝7 的 acb 值，n＝−3..0。"""
    d = acb(DELTA)
    d1 = acb(1 + DELTA)
    L, P2, Z3 = LOG2, PI_SQ, ZETA3
    s = {}
    s[-3] = -fa(Fraction(16, 9)) / d ** 2 - fa(Fraction(16, 9)) / (d * d1)
    s[-2] = (-fa(Fraction(32, 9)) * (1 - L) / d ** 2
             - (320 - 192 * L) / (27 * d)
             - fa(Fraction(76, 27)) / d1)
    s[-1] = (-fa(Fraction(4, 27)) * (24 * L * L - 48 * L + P2) / d ** 2
             - fa(Fraction(4, 27)) * (72 * L * L - 208 * L + 64 + 5 * P2) / d
             + 4 * (100 - 3 * P2) / (81 * d1)
             - fa(Fraction(8, 81)) * (72 * L * L - 297 * L + 229 + 6 * P2))
    s[0] = (fa(Fraction(8, 27)) * (8 * L ** 3 - 24 * L * L + P2 * L - P2
                                   + 26 * Z3) / d ** 2
            + fa(Fraction(16, 81)) * (48 * L ** 3 - 192 * L * L
                                      + (96 + 9 * P2) * L - 11 * P2
                                      + 93 * Z3) / d
            + (57 * P2 - 616 - 720 * Z3) / (243 * d1)
            + fa(Fraction(2, 243)) * (1440 * L ** 3 - 7308 * L * L
                                      + (6600 + 360 * P2) * L - 687 * P2
                                      + 1552 + 1584 * Z3)
            + fa(Fraction(2 * DELTA, 81)) * (192 * L ** 3 - 1188 * L * L
                                             + (1832 + 48 * P2) * L
                                             - 125 * P2 - 416 + 96 * Z3))
    return s


# ::Chapter:: 自检 (a)：pp 成员被积函数级对照


def check_a(pp_rows):
    """01 的 lhs_direct("++") vs 03 的 fam_val 装配 pp 成员。

    成员＝i^{a1+a2}·½[K(c=0)−K(c=1)]：θ(Δ) 支上 M1＝−M0、θ(−Δ) 支上
    M1＝M0，故 ½[K0−K1]＝θ(Δ) 支的 c=0 核积分——swap 行按支过滤、
    swap=1 在 t1↔t2 交换点取 fam_val(−EJ1,−EJ2)（01 的换元一致）。
    """
    rng = random.Random(20261126)
    worst = 0.0
    raw = []
    with open(os.path.join(RT, "pp_expansion.tsv"), encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("swap"):
                continue
            p = line.rstrip("\n").split("\t")
            raw.append((int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]),
                        int(p[5]), int(p[6]), Fraction(p[7]), Fraction(p[8])))
    for _ in range(6):
        pt = X01.rand_pt(rng)
        chamber = 1 if pt["t1"] > pt["t2"] else -1
        ptx = dict(pt)
        ptx["t1"], ptx["t2"] = pt["t2"], pt["t1"]
        lhs = X01.lhs_direct("++", pt)
        rhs = acb(0)
        for (swap, a1, a2, b1, b2, p1, p2, cre, cim) in raw:
            if (swap == 0) != (chamber == 1):
                continue
            if swap == 0:
                ej1, ej2, q = pt["e1"], pt["e2"], pt
            else:
                ej1, ej2, q = pt["e2"], pt["e1"], ptx
            m = ipow(a1 + a2) * X03.fam_val(0, a1, a2, b1, b2, -ej1, -ej2, q)
            rhs = rhs + (fa(cre) + I * fa(cim)) * (fa(pt["e1"]) ** p1) \
                * (fa(pt["e2"]) ** p2) * m
        rel = float(abs(lhs - rhs)) / (float(abs(lhs)) or 1.0)
        worst = max(worst, rel)
    return worst


# ::Chapter:: 主流程


def _grid(tag):
    """两组独立几何 t 网格（有理比 8/9）：A＝2^−5·(8/9)^i，i=0..41
    （t₄₁≈2.5e−4）；B＝A×3/2（同比值、错开锚点，供 A/B 互证）。
    42 点与外推基 (j≤13)×(k≤2)＝42 个配平（插值而非最小二乘）；
    比率 8/9（取代旧 9/14×12 点）在相同深度下把 j 截断从 ≤3 提到
    ≤13，深度不加深（V 侧 δ_V＝t 的成本 ∝1/t）。"""
    base = [Fraction(2) ** (-5) * Fraction(8, 9) ** i for i in range(42)]
    if tag == "A":
        return base
    return [t * Fraction(3, 2) for t in base]


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    os.makedirs(OUT, exist_ok=True)
    log = []

    def say(s):
        log.append(s)
        print(s)

    tab = load_tables()
    layers = load_words()
    say("[load] pp %d 行、mixed %d 行、CO 行 %d（键 %d）、词和层 %s"
        % (len(tab["pp"]), len(tab["mx"]), len(tab["rows"]),
           len(tab["phkey"]),
           ",".join("%d:%d" % (n, len(e)) for n, e in layers)))

    # ---- σ-对称性 H1 边界拷贝修正（根因与证据链见 corr_init）----
    corr_init(layers, say)

    # ---- 自检 (a) ----
    worst_a = check_a(tab["pp"])
    say("[a] pp 成员被积函数（01 lhs_direct vs 03 fam_val）: max rel %.3e"
        % worst_a)
    ok_a = worst_a < CHECK_A_REL

    # ---- 两组 t 网格逐点装配（每网格一次 06c 全点求值：42 t×4 族点）----
    results = {}
    for tag in ("A", "B"):
        ts = _grid(tag)
        gpts = []
        for ti, t in enumerate(ts):
            _, _, p4 = trajectory(t)
            for pid in PIDS:
                gpts.append(("%s%02d_%s" % (tag, ti, pid),
                             p4[pid][2], p4[pid][3]))
        gvals = X06c.evaluate(gpts, digits=60)
        ctx.prec = 440    # 06c 解析自设 ~266 位（digits=60），恢复装配精度
        # P3 型点（v<0）u 侧换 −iπ 叶（对 06c 主值输出取共轭，V 侧保持
        # 主值）：+i0 处方判定链见文件头；u 块收缩对叶不敏感（单值），
        # 修正实际作用于带 log(−u)＝log|u|+iπ 的 DP/尾零词 → n≥2 层。
        for name, _pu, _pv in gpts:
            if _pv < 0:
                g = dict(gvals[name])
                g["U"] = [x.conjugate() for x in g["U"]]
                gvals[name] = g
        res_list = []
        rdat = {"ts": [str(t) for t in ts], "E1": [], "E2": [], "sA": [], "sB": []}
        jpath = os.path.join(OUT, "run_data_%s.json" % tag.lower())
        for ti, t in enumerate(ts):
            per = {pid: gvals["%s%02d_%s" % (tag, ti, pid)] for pid in PIDS}
            res = assemble_t(t, per, tab, layers)
            res_list.append(res)
            rdat["E1"].append(str(res["E1"]))
            rdat["E2"].append(str(res["E2"]))
            for key in ("sA", "sB"):
                rdat[key].append({str(m): [str(res[key][m].real),
                                           str(res[key][m].imag)]
                                  for m in range(-6, 1)})
            with open(jpath, "w", encoding="utf-8") as fh:
                json.dump(rdat, fh, ensure_ascii=False)
            say("  [%s] t %02d/%d（%s）装配＋落盘" % (tag, ti + 1, len(ts), t))
        say("  [%s] t 网格（%s 点，几何 8/9，最深 t≈%.3e）装配完成"
            % (tag, len(ts), float(ts[-1])))
        results[tag] = (ts, res_list)

    # ---- 内部自检：c₋₄..c₋₆≈0、双半径互差（论文对表见 check_amplitude）----
    ok_zero = ok_dual = True
    worst_zero = worst_dual = 0.0
    for tag in ("A", "B"):
        ts, res_list = results[tag]
        for t, res in zip(ts, res_list):
            for tagc in ("sA", "sB"):
                m3 = float(abs(res[tagc][-3])) or 1.0
                for m in (-4, -5, -6):
                    relz = float(abs(res[tagc][m])) / m3
                    worst_zero = max(worst_zero, relz)
                    if relz > ZERO_REL:
                        ok_zero = False
            d = float(abs(res["sA"][-3] - res["sB"][-3])) \
                / (float(abs(res["sA"][-3])) or 1.0)
            worst_dual = max(worst_dual, d)
            if d > ZERO_REL:
                ok_dual = False
    say("[d] c−4..c−6 vs c−3: max rel %.3e（阈 %g）" % (worst_zero, ZERO_REL))
    say("[d] 双半径 A/B（s−3）: max rel %.3e" % worst_dual)
    rho = results["A"][1][0]["rho"]
    say("[d] 分母根模下界 rA=%s rB=%s rho>=%s"
        % (results["A"][1][0]["rA"], results["A"][1][0]["rB"],
           float(rho) if rho is not None else "n/a"))

    # ---- t 外推 → sₙ(0)，落 finals.json（论文对表由 check_amplitude 读此件）----
    say("")
    say("[h] 外推基 {t^j, j≤13}（14 基×42 点 LSQ，无 log 项），两组网格：")
    fdat = {}
    for tag in ("A", "B"):
        ts, res_list = results[tag]
        s0v, resid = {}, {}
        for n in range(-3, 1):
            s0, rr = extrapolate(ts, [r["sA"][n] for r in res_list])
            s0v[n] = s0
            resid[n] = rr
        fdat[tag] = {str(n): [str(s0v[n].real), str(s0v[n].imag)]
                     for n in range(-3, 1)}
        for n in range(-3, 1):
            say("  [%s] s%d(0) = %s   拟合残差 %.2e"
                % (tag, n, s0v[n].str(16), float(resid[n])))
    with open(os.path.join(OUT, "finals.json"), "w", encoding="utf-8") as fh:
        json.dump(fdat, fh, ensure_ascii=False)

    ok = ok_a and ok_zero and ok_dual
    say("")
    say("[v] 计算自检: %s（论文对表见 check_massless_bubble/check_amplitude.py）"
        % ("PASS" if ok else "FAIL"))
    with open(os.path.join(OUT, "assemble_report.txt"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("\n".join(log) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
