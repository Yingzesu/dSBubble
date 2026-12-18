# -*- coding: utf-8 -*-
"""check_04_cde_paper_mlchi3_06c —— 06 之 (c)：快速 GPL 词求值驱动＋shuffle DP＋Chen 拆分装配。

用途：对给定（有理）(u,v) 点批量求值 05/05b 词和所需的全部 G 词值
  （u 侧 ["0","-1","1/v","-1/v"] 宗量 u；v 侧 ["0","1","-1"] 宗量 v；词长 0..6），
  产出 {pid: {"U": [acb×5461], "V": [acb×1093], "G1": float, "G2": float}}，
  契约与 06b.evaluate 相同（供 06 装配收缩直接换用）。
实现思路：C++（cln，06c_fast_gpl.cpp）嵌套和求值"无尾零"词，|u|≥1（P2）时
  另出 U1＝G(w;3/5) 全词表与 U2＝β 移位值（宗量 1），u≤−1（跨字母 −1 的
  钳缩点 σP3/σP4）时出 U1＝G(w;z_start) 直接表＋逐段 β 帧 F00..Fnn；本驱动
  以 28 路进程池按 (点, 词切片=8) 并行跑，合并后 Python 端补代数结构：
  (1) 空词＝1；(2) 尾零词 shuffle 归约 DP：
      (k+1)·G(w,0) = log u·G(w) − Σ_{p=0}^{n−k−1} G(w⊕_p 0)，
      母词/插入词尾零数严格＝k（低于被求词的 k+1），按尾零数升层无环；
  (3) P2 链式拆分装配：G(w;u) = Σ_r G_β(w[:r]; 1)·G(w[r:]; 3/5)
      （Chen 路径拼接：前缀走 [m0,u] 的 β 拉回帧、后缀在 [0,m0] 直接
      求值；1-形式拉回恒等，无 Δ 因子。2 词数值验证：装配 vs 直接
      −Li₂(uv) 残差 2.7e−73；注意 1 词检验区分不了方向，方向以
      t₁>…>t_n 分域推导为准）。
  (4) T± 多帧链式装配：C++ 逐段出 β 帧（路径 0→z_start(−17/20±7i/20)→
      u±2i/5→折半链→u，帧字母 (a−P)/(Q−P) 全 |β|>1、宗量 1），Python 端
      自底向上成对合并 M(w)＝Σ_r F(w[:r])·M(w[r:])；T+/T−＝路径在 u 的
      上/下侧＝字母 −1 的 ±i0 两支；z_start 表尾零 DP 用主值复 log
      （[0,z_start] 不穿负实轴）。
自检（每点）：空词＝1、G(1/v;u)=log(1−uv)、G(−1/v;u)=log(1+uv)、
  G(1;v)=log(1−v)、G(−1;v)=log(1+v)；|uv|<0.5 时加 Li₂ 级数
  （G(0,1/v;u)=−Li₂(uv)）；每点 12 组 U＋6 组 V shuffle 恒等式（词对
  取无尾零者，shuffle 末字母必非零，只检验 C++ 直接值；尾零词 DP 由
  _main 的 [2] 拆分对照与 [3] GiNaC 全词交叉验证）。
  G1/G2＝各点自检残差最大值，超 1e−35 抛错。
依赖：WSL Ubuntu-22.04 /usr/local 的 cln（06c_fast_gpl.cpp 编译为 ggpl_fast）；
  flint（arb/acb）解析；无 GiNaC（仅 _main 交叉验证时调用 06b）；
  FastGPL（Wang/Yang/Zhou arXiv:2112.04122，源码长期包 FASTGPL_HOME，WSL
  构建 libFastGPL.a，双精度 weight≤6）作 |u|>1 区独立 oracle（GiNaC 死区，
  06c GiNaC 交叉验证覆盖不到的钳缩几何）。
"""

import itertools
import math
import os
import random
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

from flint import acb, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "../../../..", "common")))
from paths import PATHS
OUT_DIR = os.path.join(PATHS["CHI3_AMPRT"], "06_fast_gpl")
STAGE_DIR = os.path.join(OUT_DIR, "stage")
RUN_DIR = os.path.join(OUT_DIR, "runs")
WSL_JOB = "/root/000_working_space/dSibpCDE/ggpl_fast"
WSL_FG = "/root/000_working_space/dSibpCDE/FastGPL"
CPP_NAME = "0508_fast_gpl.cpp"
ORACLE_CPP = "0508_oracle_fastgpl.cpp"
FG_STAGE = os.path.join(OUT_DIR, "stage_fg")
WSL_DIST = "Ubuntu-22.04"

U_TOKENS = ["0", "-1", "1/v", "-1/v"]  # = X05.U_ALPHABET（token 下标 0..3）
V_TOKENS = ["0", "1", "-1"]            # = X05.V_ALPHABET（token 下标 0..2）
DIGITS = 50
SPLIT_M = Fraction(3, 5)               # Chen 拆分点（0.6，避开全部字母）
NPROC = 28
NSLICE = 8
G1_MAX = 1e-35
G2_MAX = 1e-35
TOK_ID_U = {t: i for i, t in enumerate(U_TOKENS)}
TOK_ID_V = {t: i for i, t in enumerate(V_TOKENS)}


def all_words(tokens, maxlen=6):
    """规范词表：按长度、再按 token 字典序；含空词（G()=1）。同 06b。"""
    out = [()]
    for L in range(1, maxlen + 1):
        for combo in itertools.product(tokens, repeat=L):
            out.append(tuple(combo))
    return out


WORDS_U = all_words(U_TOKENS)
WORDS_V = all_words(V_TOKENS)
WORD_ID_U = {w: i for i, w in enumerate(WORDS_U)}
WORD_ID_V = {w: i for i, w in enumerate(WORDS_V)}
_FACT = [math.factorial(k) for k in range(8)]

# 固定种子抽取的 shuffle 检验词对（均无尾零：shuffle 末字母必非零，
# 全部落在 C++ 直接求值域；词＝token 字符串元组，同 WORDS_U/V 键约定）
def _pick_pairs(tokens, word_id, npair, seed):
    rng = random.Random(seed)
    pairs = set()
    while len(pairs) < npair:
        a = tuple(rng.choice(tokens) for _ in range(rng.randint(2, 4)))
        b = tuple(rng.choice(tokens) for _ in range(rng.randint(2, 4)))
        if a[-1] == "0" or b[-1] == "0":
            continue
        if len(a) + len(b) > 6:
            continue
        if a in word_id and b in word_id and (a, b) not in pairs:
            pairs.add((a, b))
    return sorted(pairs)


PAIRS_U = _pick_pairs(U_TOKENS, WORD_ID_U, 12, 20261126)
PAIRS_V = _pick_pairs(V_TOKENS, WORD_ID_V, 6, 20261127)


def _shuffles(a, b):
    """全部交错（含重复），保持各自内部顺序。同 06b。"""
    if not a:
        return [tuple(b)]
    if not b:
        return [tuple(a)]
    return [(a[0],) + s for s in _shuffles(a[1:], b)] + [
        (b[0],) + s for s in _shuffles(a, b[1:])
    ]


def _wsl_path(win_path):
    """F:\\a\\b → /mnt/f/a/b。"""
    p = win_path.replace("\\", "/")
    drive = p[0].lower()
    return "/mnt/" + drive + p[2:]


def _wsl(cmd, timeout=10800):
    """WSL 内执行 bash 命令，返回 (rc, stdout)。UTF-8 解码（WSL 侧输出）。"""
    r = subprocess.run(
        ["wsl", "-d", WSL_DIST, "bash", "-lc", cmd],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        timeout=timeout)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


def _ensure_binary():
    """WSL job 目录就位 + 源比新才重编译（mtime 对比）。"""
    src_win = os.path.join(HERE, CPP_NAME)
    src_wsl = WSL_JOB + "/scripts/" + CPP_NAME
    _wsl("mkdir -p %s/scripts" % WSL_JOB)
    _wsl("cp -f %s %s" % (_wsl_path(src_win), src_wsl))
    rc, out = _wsl(
        'if [ ! -x %s/ggpl_fast ] || [ %s -nt %s/ggpl_fast ]; then '
        "g++ -O2 -o %s/ggpl_fast %s -lcln 2>&1; fi"
        % (WSL_JOB, src_wsl, WSL_JOB, WSL_JOB, src_wsl))
    if rc != 0:
        raise RuntimeError("编译失败:\n" + out)
    rc, out = _wsl("test -x %s/ggpl_fast" % WSL_JOB)
    if rc != 0:
        raise RuntimeError("二进制缺失:\n" + out)


def _ensure_fastgpl():
    """FastGPL 库（WSL）与 oracle 驱动就位；库缺失时从长期包 FASTGPL_HOME 复制构建。
    返回 None；失败抛 RuntimeError。"""
    lib = WSL_FG + "/build/src/libFastGPL.a"
    rc, out = _wsl("test -f %s" % lib)
    if rc != 0:
        # 长期包_home（外部依赖，惯例 FASTGPL_HOME）；项目内不再存副本
        src_win = os.path.normpath(os.environ["FASTGPL_HOME"])
        rc, out = _wsl(
            "rm -rf %s && mkdir -p %s && cp -r %s/. %s/ && "
            "mkdir -p %s/build && cd %s/build && "
            "cmake -DCMAKE_BUILD_TYPE=Release .. >fg_build.log 2>&1 && "
            "make -j16 >>fg_build.log 2>&1" % (
                WSL_FG, WSL_FG, _wsl_path(src_win), WSL_FG, WSL_FG, WSL_FG))
        if rc != 0:
            raise RuntimeError("FastGPL 构建失败:\n%.4000s" % out)
        rc, out = _wsl("test -f %s" % lib)
        if rc != 0:
            raise RuntimeError("FastGPL 库缺失:\n%.4000s" % out)
    dsrc = WSL_JOB + "/scripts/" + ORACLE_CPP
    _wsl("mkdir -p %s/scripts" % WSL_JOB)
    _wsl("cp -f %s %s" % (_wsl_path(os.path.join(HERE, ORACLE_CPP)), dsrc))
    rc, out = _wsl(
        'if [ ! -x %s/ggpl_oracle ] || [ %s -nt %s/ggpl_oracle ]; then '
        "g++ -O2 -o %s/ggpl_oracle %s -I%s/include -L%s/build/src "
        "-lFastGPL 2>&1; fi" % (WSL_JOB, dsrc, WSL_JOB, WSL_JOB, dsrc,
                                WSL_FG, WSL_FG))
    if rc != 0:
        raise RuntimeError("oracle 编译失败:\n" + out)
    rc, out = _wsl("test -x %s/ggpl_oracle" % WSL_JOB)
    if rc != 0:
        raise RuntimeError("oracle 二进制缺失:\n" + out)


def _fastgpl_oracle(points):
    """FastGPL 独立 oracle：points＝[(pid,u,v),...]，u<0 时驱动内部 λ=−1
    归一到 x≥0；全 +1/全 −1 符号向量两跑＝跨越字母的 ±i0 两支。
    返回 {pid: {"U+": {id:(re,im)}, "U-": {…}, "E": set(错词 id)}}。"""
    if os.path.isdir(FG_STAGE):
        shutil.rmtree(FG_STAGE)
    os.makedirs(FG_STAGE)
    with open(os.path.join(FG_STAGE, "points.txt"), "w") as f:
        for pid, u, v in points:
            f.write("%s %d %d %d %d D\n" % (pid, u.numerator, u.denominator,
                                            v.numerator, v.denominator))
    with open(os.path.join(FG_STAGE, "words_u.txt"), "w") as f:
        for w in WORDS_U:
            f.write(" ".join(str(TOK_ID_U[t]) for t in w) + "\n")
    _ensure_fastgpl()
    rc, out = _wsl("%s/ggpl_oracle %s" % (WSL_JOB, _wsl_path(FG_STAGE)),
                   timeout=7200)
    if rc != 0:
        raise RuntimeError("ggpl_oracle 失败 rc=%d:\n%.4000s" % (rc, out))
    res = {}
    cur = None
    for line in out.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "P":
            cur = res.setdefault(parts[1],
                                 {"U+": {}, "U-": {}, "E": set()})
        elif parts[0] in ("U+", "U-") and cur is not None and len(parts) >= 4:
            cur[parts[0]][int(parts[1])] = (float(parts[2]), float(parts[3]))
        elif parts[0] == "E" and cur is not None:
            cur["E"].add(int(parts[1]))
    return res


def _mode_of(u):
    """u≥1（P2）→ S 拆分；u≤−1（跨字母 −1 钳缩几何，σP3/σP4）→ T 链
    （默认上侧；i0 分支由调用方经 modes 指定）；否则直接式。"""
    if u >= 1:
        return "S"
    if u <= -1:
        return "T+"
    return "D"


def _write_stage(points, force_split=None, modes=None):
    """落盘 stage/：points.txt（含 mode 列）、words_u.txt、words_v.txt。"""
    if os.path.isdir(STAGE_DIR):
        shutil.rmtree(STAGE_DIR)
    os.makedirs(STAGE_DIR)
    with open(os.path.join(STAGE_DIR, "points.txt"), "w") as f:
        for pid, u, v in points:
            mode = (modes or {}).get(pid) or force_split or _mode_of(u)
            if abs(v) >= 1:
                raise ValueError("v 侧需 |v|<1（两模式都走直接式）: pid=%s v=%s"
                                 % (pid, v))
            f.write("%s %d %d %d %d %s\n" % (pid, u.numerator, u.denominator,
                                             v.numerator, v.denominator, mode))
    with open(os.path.join(STAGE_DIR, "words_u.txt"), "w") as f:
        for w in WORDS_U:
            f.write(" ".join(str(TOK_ID_U[t]) for t in w) + "\n")
    with open(os.path.join(STAGE_DIR, "words_v.txt"), "w") as f:
        for w in WORDS_V:
            f.write(" ".join(str(TOK_ID_V[t]) for t in w) + "\n")


def _run_task(pidx, pid, s, digits):
    """跑 (点 pidx, 词切片 s)：u/v 侧各切 NSLICE 片。返回输出串。"""
    nu, nv = len(WORDS_U), len(WORDS_V)
    ulo, uhi = s * nu // NSLICE, (s + 1) * nu // NSLICE
    vlo, vhi = s * nv // NSLICE, (s + 1) * nv // NSLICE
    rc, out = _wsl("%s/ggpl_fast %s %d %d %d %d %d %d"
                   % (WSL_JOB, _wsl_path(STAGE_DIR), digits,
                      ulo, uhi, vlo, vhi, pidx))
    if rc != 0:
        raise RuntimeError("ggpl_fast 失败 (pid=%s 片=%d rc=%d):\n%.4000s"
                           % (pid, s, rc, out))
    return out


def _parse_prec(digits):
    return int(3.45 * (digits + 15)) + 8


def _pval(re_s, im_s, prec):
    """cln 十进制串（实/虚部分开打印）→ acb（S/F/D/L/E 指数记号归一为 e）。"""
    for m in ("S", "F", "D", "L", "E"):
        re_s = re_s.replace(m, "e")
        im_s = im_s.replace(m, "e")
    ctx.prec = prec
    return acb(arb(re_s), arb(im_s))


def _merge(point_pids, outs, digits):
    """按 (pidx, 片) 输出合并：{pid: {"U":…,"U1":…,"U2":…,"V":…}}（含 None 槽）。"""
    prec = _parse_prec(digits)
    res = {pid: {"U": [None] * len(WORDS_U), "U1": [None] * len(WORDS_U),
                 "U2": [None] * len(WORDS_U), "V": [None] * len(WORDS_V),
                 "F": {}}
           for pid in point_pids}
    cur = None
    for out in outs:
        for line in out.splitlines():
            parts = line.split()
            if len(parts) < 2:
                continue
            tag = parts[0]
            if tag == "P":
                cur = res[parts[1]]
            elif tag in ("U", "U1", "U2", "V"):
                if cur is None or len(parts) < 4:
                    raise RuntimeError("格式坏行: %r" % line)
                cur[tag][int(parts[1])] = _pval(parts[2], parts[3], prec)
            elif tag[0] == "F" and tag[1:].isdigit():
                if cur is None or len(parts) < 4:
                    raise RuntimeError("格式坏行: %r" % line)
                lst = cur["F"].setdefault(int(tag[1:]),
                                          [None] * len(WORDS_U))
                lst[int(parts[1])] = _pval(parts[2], parts[3], prec)
    return res


def _trailing(w):
    """词的尾零字母个数（token 为字符串，"0" 即零字母）。"""
    k = 0
    while k < len(w) and w[len(w) - 1 - k] == "0":
        k += 1
    return k


def _fill_dp(vals, words, word_id, logu):
    """原位补尾零词（含全零词）：按尾零数升层 shuffle 归约。
    (k+1)G(w,0)=logu·G(w)−Σ_{p≤n−kw−1}G(w⊕_p 0)；母词与插入词尾零数均严格
    低于被求词（无环）；全零母词走 log^n/n! 闭式（与 DP 互相印证）。
    """
    by = {}
    for wid, w in enumerate(words):
        k = _trailing(w)
        if k:
            by.setdefault(k, []).append(wid)
    for k in sorted(by):
        for wid in by[k]:
            w = words[wid][:-1]              # 尾零数 k−1 的母词
            kw = _trailing(w)
            if kw == len(w):                 # 母词全零
                g = logu ** len(w) / _FACT[len(w)]
            else:
                g = vals[word_id[w]]
            acc = logu * g
            for p in range(len(w) - kw):     # "0" 插在母词尾零块之前
                ins = w[:p] + ("0",) + w[p:]
                acc = acc - vals[word_id[ins]]
            vals[wid] = acc / (kw + 1)


def _chain_step(m_old, f_new):
    """Chen 成对合并：M_new(w)＝Σ_r F_new(w[:r])·M_old(w[r:])。
    词前缀走新段（路径最靠后）的 β 帧表 f_new，后缀走已累积旧路径表 m_old；
    1-形式拉回恒等，无 Δ 因子。m_old/f_new＝完整词值表。"""
    out = [acb(0)] * len(WORDS_U)
    for wid, w in enumerate(WORDS_U):
        acc = acb(0)
        for r in range(len(w) + 1):
            acc = acc + f_new[WORD_ID_U[w[:r]]] * m_old[WORD_ID_U[w[r:]]]
        out[wid] = acc
    return out


def _split_assemble(u1, u2):
    """S 模式 Chen 拆分装配：G(w;u)=Σ_r G_β(w[:r];1)·G(w[r:];3/5)。
    （u2＝[3/5,u] 的 β 帧表、u1＝[0,3/5] 直接值表；等价于单帧链步。）"""
    return _chain_step(u1, u2)


def _qac(fr):
    """Fraction/int → acb（acb(Fraction) 不支持，num/den 显式除）。"""
    if isinstance(fr, Fraction):
        return acb(fr.numerator) / acb(fr.denominator)
    return acb(fr)


def _check_point(pid, U, V, u, v, digits):
    """每点自检：空词、两闭式、（|uv|<0.5 时）Li₂ 级数、shuffle 恒等式。
    返回 (g1, g2)＝闭式/ shuffle 最大残差（绝对值）。"""
    prec = _parse_prec(digits)
    ctx.prec = prec
    g1 = g2 = 0.0
    g1 = max(g1, float((U[0] - acb(1)).abs_upper()),
             float((V[0] - acb(1)).abs_upper()))
    # G(1/v;u)=log(1−uv)、G(−1/v;u)=log(1+uv)（flint 复算）
    ref1 = (_qac(1 - u * v)).log()
    e = (U[WORD_ID_U[("1/v",)]] - ref1).abs_upper()
    g1 = max(g1, float(e))
    ref2 = (_qac(1 + u * v)).log()
    e = (U[WORD_ID_U[("-1/v",)]] - ref2).abs_upper()
    g1 = max(g1, float(e))
    # V 侧闭式：G(1;v)=log(1−v)、G(−1;v)=log(1+v)
    e = (V[WORD_ID_V[("1",)]] - (_qac(1 - v)).log()).abs_upper()
    g1 = max(g1, float(e))
    e = (V[WORD_ID_V[("-1",)]] - (_qac(1 + v)).log()).abs_upper()
    g1 = max(g1, float(e))
    # G(0,1/v;u) = −Li₂(uv)：|uv|<0.5 时级数复算
    if abs(u * v) < Fraction(1, 2):
        zc = _qac(u * v)
        s = acb(0)
        zk = acb(1)
        for k in range(1, 200):
            zk = zk * zc
            s = s + zk / (k * k)
        e = (U[WORD_ID_U[("0", "1/v")]] + s).abs_upper()
        g1 = max(g1, float(e))
    # shuffle 恒等式：G(a)·G(b)=Σ G(交错)
    for word_id, pairs, lst in ((WORD_ID_U, PAIRS_U, U),
                                (WORD_ID_V, PAIRS_V, V)):
        for a, b in pairs:
            lhs = lst[word_id[a]] * lst[word_id[b]]
            rhs = acb(0)
            for sh in _shuffles(a, b):
                rhs = rhs + lst[word_id[sh]]
            e = (lhs - rhs).abs_upper()
            g2 = max(g2, float(e))
    return g1, g2


def evaluate(points, digits=DIGITS, force_split=None, modes=None):
    """主入口：points＝[(pid, Fraction u, Fraction v), ...]；
    返回 {pid: {"U": [acb×5461], "V": [acb×1093], "G1": float, "G2": float}}。
    自检超阈抛 AssertionError；force_split="S" 强制全点拆分（仅验证用）；
    modes＝{pid: "T+"|"T-"} 指定跨字母点的 i0 分支（u≤−1 默认 "T+"）。
    """
    _write_stage(points, force_split, modes)
    _ensure_binary()
    tasks = [(pidx, pid, s) for pidx, (pid, _, _) in enumerate(points)
             for s in range(NSLICE)]
    outs = [None] * len(tasks)
    with ThreadPoolExecutor(max_workers=NPROC) as ex:
        futs = {ex.submit(_run_task, pidx, pid, s, digits): i
                for i, (pidx, pid, s) in enumerate(tasks)}
        for fut, i in futs.items():
            outs[i] = fut.result()
    merged = _merge([pid for pid, _, _ in points], outs, digits)
    ctx.prec = _parse_prec(digits)
    result = {}
    for pidx, (pid, u, v) in enumerate(points):
        d = merged[pid]
        mode = (modes or {}).get(pid) or force_split or _mode_of(u)
        # 缺口检查：C++ 只算无尾零词且不输出空词（id 0 与尾零槽由 Python 补）；
        # U2/F 帧（β 帧字母无零元）除 id 0 外须全齐
        need = {"V": True, "U": mode == "D", "U1": mode != "D",
                "U2": mode == "S"}
        for key, needed in need.items():
            lst = d[key]
            if not needed:
                continue
            if not any(x is not None for x in lst):
                raise RuntimeError("侧全缺 pid=%s %s" % (pid, key))
            words = WORDS_V if key == "V" else WORDS_U
            for i, x in enumerate(lst):
                if i and x is None and (key == "U2" or _trailing(words[i]) == 0):
                    raise RuntimeError("词值缺口 pid=%s %s id=%d" % (pid, key, i))
        if mode in ("T+", "T-"):
            for fi, lst in d["F"].items():
                if not any(x is not None for x in lst):
                    raise RuntimeError("帧全缺 pid=%s F%02d" % (pid, fi))
                for i, x in enumerate(lst):
                    if i and x is None:
                        raise RuntimeError("帧值缺口 pid=%s F%02d id=%d"
                                           % (pid, fi, i))
        # v 侧：直接值＋DP
        logv = _qac(v).log()
        Vf = d["V"]
        Vf[0] = acb(1)
        _fill_dp(Vf, WORDS_V, WORD_ID_V, logv)
        if any(x is None for x in Vf):
            raise RuntimeError("V 侧仍有缺口 pid=%s" % pid)
        # u 侧
        if mode == "S":
            U1 = d["U1"]
            U1[0] = acb(1)
            _fill_dp(U1, WORDS_U, WORD_ID_U, _qac(SPLIT_M).log())
            if any(x is None for x in U1):
                raise RuntimeError("U1 侧仍有缺口 pid=%s" % pid)
            U2 = d["U2"]
            U2[0] = acb(1)
            U = _split_assemble(U1, U2)
        elif mode in ("T+", "T-"):
            # T 链：U1＝z_start 直接表（尾零 DP 用主值复 log）＋逐帧成对合并；
            # 帧序 F00..自底向上＝路径最早段最先并入（词后缀走旧路径表）
            tsign = 1 if mode == "T+" else -1
            U1 = d["U1"]
            U1[0] = acb(1)
            zst = (acb(-17) + acb(0, tsign * 7)) / acb(20)
            _fill_dp(U1, WORDS_U, WORD_ID_U, zst.log())
            if any(x is None for x in U1):
                raise RuntimeError("U1 侧仍有缺口 pid=%s" % pid)
            U = U1
            for fi in sorted(d["F"]):
                F = d["F"][fi]
                F[0] = acb(1)
                if any(x is None for x in F):
                    raise RuntimeError("帧缺口 pid=%s F%02d" % (pid, fi))
                U = _chain_step(U, F)
        else:
            U = d["U"]
            U[0] = acb(1)
            _fill_dp(U, WORDS_U, WORD_ID_U, _qac(u).log())
            if any(x is None for x in U):
                raise RuntimeError("U 侧仍有缺口 pid=%s" % pid)
        g1, g2 = _check_point(pid, U, Vf, u, v, digits)
        if not (g1 < G1_MAX):
            raise AssertionError("g1 闭式超阈 pid=%s: %g" % (pid, g1))
        if not (g2 < G2_MAX):
            raise AssertionError("g2 shuffle 超阈 pid=%s: %g" % (pid, g2))
        result[pid] = {"U": U, "V": Vf, "G1": g1, "G2": g2}
    return result


def _main():
    """验证跑：(1) 2 个通用点全部自检；(2) P1 型点直接/强制拆分双算对照；
    (3) 对 06b（GiNaC，Digits=50）全词交叉对照；(4) P3 型点 D vs 强制 T± 链
    内部对照；(5) FastGPL 独立 oracle（D 点自检＋σP3 钳缩点 2×2 分支配对）。
    报告落 results_temp/06_fast_gpl/。"""
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    os.makedirs(RUN_DIR, exist_ok=True)
    lines = ["06c 快速 GPL 求值器验证（digits=%d, NPROC=%d, NSLICE=%d）"
             % (DIGITS, NPROC, NSLICE), ""]
    ok = True

    # (1) 通用点
    pts = [("t0", Fraction(3, 10), Fraction(2, 7)),
           ("t1", Fraction(1, 5), Fraction(4, 13))]
    t = time.time()
    g = evaluate(pts)
    lines.append("[1] 通用点自检: G1=%.3e G2=%.3e（%.1fs）"
                 % (max(g[p]["G1"] for p in g), max(g[p]["G2"] for p in g),
                    time.time() - t))

    # (2) P1 型点（t=2^−5 → u=E2/E1<1）：直接式 vs 强制 Chen 拆分
    t5 = Fraction(1, 32)
    E1 = Fraction(1) / (1 - 2 * t5)
    E2 = Fraction(1) / (1 - t5)
    u1p = Fraction(E2, E1)
    v1p = Fraction(1, E2)
    gd = evaluate([("p1d", u1p, v1p)])
    gs = evaluate([("p1s", u1p, v1p)], force_split="S")
    worst = 0.0
    for i in range(len(WORDS_U)):
        e = (gd["p1d"]["U"][i] - gs["p1s"]["U"][i]).abs_upper()
        worst = max(worst, float(e))
    lines.append("[2] P1 点直接/拆分对照: max|ΔU|=%.3e" % worst)
    if not (worst < 1e-30):
        ok = False
        lines.append("  FAIL 拆分装配")

    # (3) GiNaC 交叉对照（06b，慢；放宽其 g1/g2 阈与超时）
    lines.append("[3] GiNaC 交叉对照（06b digits=50, 2 点）…")
    print("\n".join(lines))
    sys.stdout.flush()
    import importlib.util
    _x06b_spec = importlib.util.spec_from_file_location(
        "X06b", os.path.join(HERE, "0507_gpl_eval.py"))
    X06b = importlib.util.module_from_spec(_x06b_spec)
    _x06b_spec.loader.exec_module(X06b)
    X06b.G1_MAX = 1e-35
    X06b.G2_MAX = 1e-35
    _wsl_bak = X06b._wsl
    X06b._wsl = lambda cmd: _wsl(cmd, timeout=14400)
    try:
        gg = X06b.evaluate(pts, digits=50)
    finally:
        X06b._wsl = _wsl_bak
    for pid, _, _ in pts:
        wu = wv = 0.0
        for i in range(len(WORDS_U)):
            e = (g[pid]["U"][i] - gg[pid]["U"][i]).abs_upper()
            wu = max(wu, float(e))
        for i in range(len(WORDS_V)):
            e = (g[pid]["V"][i] - gg[pid]["V"][i]).abs_upper()
            wv = max(wv, float(e))
        lines.append("    pid=%s: max|ΔU|=%.3e max|ΔV|=%.3e" % (pid, wu, wv))
        if not (wu < 1e-30 and wv < 1e-30):
            ok = False
            lines.append("    FAIL 交叉对照 pid=%s" % pid)

    # (4) P3 型点（t=2^−5, u=−E2/E1∈(−1,0)）：直接式 vs 强制 T+/T− 链。
    #     绕行路径不围任何字母，但 D 模式尾零 DP 用主值 log（+iπ 侧，＝
    #     T+ 的连续辐角），T− 链终点辐角为 −π：尾零/−1 字母词合法共轭——
    #     正确对照是 T+ vs D 与 T− vs conj(D)（T 链机制内部验证）
    lines.append("[4] P3 点 D/T+/T− 链对照…")
    print("\n".join(lines))
    sys.stdout.flush()
    u3p = -E2 / E1
    v3p = -1 / E2
    gd3 = evaluate([("p3d", u3p, v3p)])
    gtp = evaluate([("p3t", u3p, v3p)], modes={"p3t": "T+"})
    gtm = evaluate([("p3t", u3p, v3p)], modes={"p3t": "T-"})
    wp = wm = 0.0
    for i in range(len(WORDS_U)):
        e = (gd3["p3d"]["U"][i] - gtp["p3t"]["U"][i]).abs_upper()
        wp = max(wp, float(e))
        e = (gd3["p3d"]["U"][i].conjugate() - gtm["p3t"]["U"][i]).abs_upper()
        wm = max(wm, float(e))
    lines.append("[4] P3 点 D/T+/T−: max|ΔU(D,T+)|=%.3e "
                 "max|ΔU(conj(D),T−)|=%.3e" % (wp, wm))
    if not (wp < 1e-30 and wm < 1e-30):
        ok = False
        lines.append("  FAIL T 链内部对照")

    # (5) FastGPL oracle 交叉：先 D 模式通用点（两符号表须＝06c，oracle 自检），
    #     再 σP3＝(1/u₃, u₃v₃)＝钳缩对 (−1,−1/v) 中点：06c T± vs FastGPL
    #     U±（全 ±1 符号向量＝两 i0 支）2×2 分支配对（<1e−8，双精度口径）
    lines.append("[5] FastGPL oracle 交叉…")
    print("\n".join(lines))
    sys.stdout.flush()
    su = Fraction(1) / u3p
    sv = u3p * v3p
    orc = _fastgpl_oracle(pts + [("sp3", su, sv)])
    for pid, _, _ in pts:
        worst = 0.0
        for tagf in ("U+", "U-"):
            for i, val in orc[pid][tagf].items():
                e = (g[pid]["U"][i] - acb(val[0], val[1])).abs_upper()
                worst = max(worst, float(e))
        lines.append("    oracle 自检 pid=%s: max|ΔU(06c,FastGPL)|=%.3e"
                     % (pid, worst))
        if not (worst < 1e-8):
            ok = False
            lines.append("    FAIL oracle 自检 pid=%s" % pid)
    gsp = evaluate([("sp3", su, sv)], modes={"sp3": "T+"})
    gsm = evaluate([("sp3", su, sv)], modes={"sp3": "T-"})
    o3 = orc["sp3"]
    ncmp = sum(1 for i in o3["U+"] if i not in o3["E"]
               and _trailing(WORDS_U[i]) == 0)
    lines.append("[5] σP3=(%d/%d, %d/%d): FastGPL 可比词 %d/%d, 错词 %d, "
                 "配对用非尾零词 %d（λ=−1 像的 0 字母 log 落正实轴、无 ±iπ "
                 "支，尾零词差 iπ 单值化项＝镜像框架口径差异；尾零词机制由 "
                 "[4] 全表覆盖）"
                 % (su.numerator, su.denominator, sv.numerator,
                    sv.denominator, len(o3["U+"]), len(WORDS_U),
                    len(o3["E"]), ncmp))
    mat = {}
    for tagc, tab in (("T+", gsp["sp3"]["U"]), ("T-", gsm["sp3"]["U"])):
        for tagf in ("U+", "U-"):
            worst = 0.0
            for i, val in o3[tagf].items():
                if i in o3["E"] or _trailing(WORDS_U[i]):
                    continue
                e = (tab[i] - acb(val[0], val[1])).abs_upper()
                worst = max(worst, float(e))
            mat[(tagc, tagf)] = worst
    for tagc in ("T+", "T-"):
        lines.append("    06c %s: vs FastGPL U+ %.3e  vs U− %.3e"
                     % (tagc, mat[(tagc, "U+")], mat[(tagc, "U-")]))
    pairing = {t: [f for f in ("U+", "U-") if mat[(t, f)] < 1e-8]
               for t in ("T+", "T-")}
    if (len(pairing["T+"]) == 1 and len(pairing["T-"]) == 1
            and pairing["T+"] != pairing["T-"]):
        lines.append("    配对: 06c T+↔FastGPL %s, T−↔%s（两支互异, PASS）"
                     % (pairing["T+"][0], pairing["T-"][0]))
    else:
        ok = False
        lines.append("    FAIL 分支配对: T+↔%s T−↔%s"
                     % (pairing["T+"], pairing["T-"]))
    lines.append("")
    lines.append("VERDICT: %s" % ("PASS" if ok else "FAIL"))
    rep = os.path.join(OUT_DIR, "val06c_report.txt")
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(rep, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("report: %s" % rep)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(_main())
