# -*- coding: utf-8 -*-
"""check_04_cde_paper_mlchi3_06b —— 06 之 (b)：GiNaC GPL 词数值求值器驱动（WSL）。

用途：对给定（有理）(u,v) 点批量求值 05/05b 词和所需的全部 G 词值：
  u 侧字母表 ["0","-1","1/v","-1/v"]（宗量 u），v 侧 ["0","1","-1"]（宗量 v），
  词长 0..6；产出 per-point {U:[acb], V:[acb]} 供 06 装配收缩。
实现思路：Windows 端生成词表/点表/shuffle 表（精确有理，大整数串）落
  results_temp/06_gpl_eval/stage/，WSL 端 g++ 编译并运行
  0507_gpl_eval.cpp（GiNaC Digits=110），回读
  gvals.txt（cln 十进制串 L/E→e 归一后 arb 解析），Python 端零收缩。
  C++ 只算 G 值；[g1] 闭式与 [g2] shuffle 自检数值打印、驱动端判阈。

依赖：WSL Ubuntu-22.04 内 /usr/local 的 GiNaC（已实测可用）；
  flint（arb/acb）解析；无 sympy、无 mpmath、无自建数值积分。
"""

import itertools
import os
import random
import shutil
import subprocess
import sys
from fractions import Fraction

from flint import acb, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "../../../..", "common")))
from paths import PATHS
STAGE_DIR = os.path.join(PATHS["CHI3_AMPRT"], "06_gpl_eval", "stage")
OUT_DIR = os.path.join(PATHS["CHI3_AMPRT"], "06_gpl_eval")
WSL_JOB = "/root/000_working_space/dSibpCDE/ggpl_eval"
CPP_NAME = "0507_gpl_eval.cpp"
WSL_DIST = "Ubuntu-22.04"

U_TOKENS = ["0", "-1", "1/v", "-1/v"]  # = X05.U_ALPHABET
V_TOKENS = ["0", "1", "-1"]            # = X05.V_ALPHABET
DIGITS = 110
G1_MAX = 1e-80
G2_MAX = 1e-80
TOK_ID_U = {t: i for i, t in enumerate(U_TOKENS)}
TOK_ID_V = {t: i for i, t in enumerate(V_TOKENS)}


def all_words(tokens, maxlen=6):
    """规范词表：按长度、再按 token 字典序；含空词（G()=1）。"""
    out = [()]
    for L in range(1, maxlen + 1):
        for combo in itertools.product(tokens, repeat=L):
            out.append(tuple(combo))
    return out


WORDS_U = all_words(U_TOKENS)
WORDS_V = all_words(V_TOKENS)
WORD_ID_U = {w: i for i, w in enumerate(WORDS_U)}
WORD_ID_V = {w: i for i, w in enumerate(WORDS_V)}


def _wsl_path(win_path):
    """F:\\a\\b → /mnt/f/a/b。"""
    p = win_path.replace("\\", "/")
    drive = p[0].lower()
    return "/mnt/" + drive + p[2:]


def _shuffles(a, b):
    """全部交错（含重复），保持各自内部顺序。"""
    if not a:
        return [tuple(b)]
    if not b:
        return [tuple(a)]
    return [(a[0],) + s for s in _shuffles(a[1:], b)] + [
        (b[0],) + s for s in _shuffles(a, b[1:])
    ]


def _build_shuffle_table():
    """固定种子随机取词对（总长 ≤5 控制交错数），u 侧 30 对＋v 侧 20 对。
    约定：u 侧 id ≥ 0；v 侧 id < 0（行内记 -1-id）。
    """
    rng = random.Random(20261126)
    lines = []

    def add_pair(id_map, a, b, off):
        ia = off(id_map[a])
        ib = off(id_map[b])
        shs = _shuffles(a, b)
        ids = [off(id_map[s]) for s in shs]
        lines.append([ia, ib, len(ids)] + ids)

    pairs = set()
    while len(pairs) < 30:
        la = rng.randint(0, 4)
        lb = rng.randint(0, 4 - la)
        a = tuple(rng.choice(U_TOKENS) for _ in range(la))
        b = tuple(rng.choice(U_TOKENS) for _ in range(lb))
        if (a, b) not in pairs:
            pairs.add((a, b))
            add_pair(WORD_ID_U, a, b, lambda i: i)
    pairs = set()
    while len(pairs) < 20:
        la = rng.randint(0, 4)
        lb = rng.randint(0, 4 - la)
        a = tuple(rng.choice(V_TOKENS) for _ in range(la))
        b = tuple(rng.choice(V_TOKENS) for _ in range(lb))
        if (a, b) not in pairs:
            pairs.add((a, b))
            add_pair(WORD_ID_V, a, b, lambda i: -1 - i)
    return lines


def _write_stage(points):
    """落盘 stage/：points.txt、words_u.txt、words_v.txt、shuffles.txt。"""
    if os.path.isdir(STAGE_DIR):
        shutil.rmtree(STAGE_DIR)
    os.makedirs(STAGE_DIR)
    with open(os.path.join(STAGE_DIR, "points.txt"), "w") as f:
        for pid, u, v in points:
            f.write("%s %d %d %d %d\n" % (pid, u.numerator, u.denominator,
                                          v.numerator, v.denominator))
    with open(os.path.join(STAGE_DIR, "words_u.txt"), "w") as f:
        for w in WORDS_U:
            f.write(" ".join(str(TOK_ID_U[t]) for t in w) + "\n")
    with open(os.path.join(STAGE_DIR, "words_v.txt"), "w") as f:
        for w in WORDS_V:
            f.write(" ".join(str(TOK_ID_V[t]) for t in w) + "\n")
    with open(os.path.join(STAGE_DIR, "shuffles.txt"), "w") as f:
        for line in _build_shuffle_table():
            f.write(" ".join(str(x) for x in line) + "\n")


def _wsl(cmd):
    """WSL 内执行 bash 命令，返回 (rc, stdout)。UTF-8 解码（WSL 侧输出）。"""
    r = subprocess.run(
        ["wsl", "-d", WSL_DIST, "bash", "-lc", cmd],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        timeout=1800)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


def _ensure_binary():
    """WSL job 目录就位 + 源比新才重编译（mtime 对比）。"""
    src_win = os.path.join(HERE, CPP_NAME)
    src_wsl = WSL_JOB + "/scripts/" + CPP_NAME
    _wsl("mkdir -p %s/scripts" % WSL_JOB)
    _wsl("cp -f %s %s" % (_wsl_path(src_win), src_wsl))
    rc, out = _wsl(
        'if [ ! -x %s/ggpl_eval ] || [ %s -nt %s/ggpl_eval ]; then '
        "g++ -O2 -o %s/ggpl_eval %s -lginac -lcln 2>&1; fi"
        % (WSL_JOB, src_wsl, WSL_JOB, WSL_JOB, src_wsl))
    if rc != 0:
        raise RuntimeError("编译失败:\n" + out)
    rc, out = _wsl("test -x %s/ggpl_eval" % WSL_JOB)
    if rc != 0:
        raise RuntimeError("二进制缺失:\n" + out)


def _parse_gvals(path):
    """读 gvals.txt：P/U/V/G1/G2/TIME 行 → {pid: {"U":..,"V":..,"G1":..,"G2":..}}。
    cln 记号 L 与 GiNaC 的 E 均归一为 e 后 arb 解析。"""
    res = {}
    cur = None
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            tag = parts[0]
            if tag == "P":
                cur = {"U": [None] * len(WORDS_U), "V": [None] * len(WORDS_V),
                       "G1": None, "G2": None}
                res[parts[1]] = cur
            elif tag in ("U", "V"):
                i = int(parts[1])
                re_s = parts[2].replace("L", "e").replace("E", "e")
                im_s = parts[3].replace("L", "e").replace("E", "e")
                # 110 位十进制串 ≈ 366 bit，须按 4*Digits 解析防截断
                ctx.prec = 4 * DIGITS
                cur[tag][i] = acb(arb(re_s), arb(im_s))
            elif tag == "G1":
                cur["G1"] = float(parts[1])
            elif tag == "G2":
                cur["G2"] = float(parts[1])
    return res


def evaluate(points, digits=DIGITS):
    """主入口：points＝[(pid, Fraction u, Fraction v), ...]；
    返回 {pid: {"U": [acb×5461], "V": [acb×1093], "G1": float, "G2": float}}。
    [g1]/[g2] 超阈抛 AssertionError。"""
    _write_stage(points)
    _ensure_binary()
    rc, out = _wsl("%s/ggpl_eval %s %d" % (WSL_JOB, _wsl_path(STAGE_DIR), digits))
    if rc != 0:
        raise RuntimeError("求值器失败 (rc=%d):\n%s" % (rc, out))
    gvals = _parse_gvals(os.path.join(STAGE_DIR, "gvals.txt"))
    if set(gvals) != {p[0] for p in points}:
        raise RuntimeError("点集不齐: %s" % sorted(gvals))
    for pid, d in gvals.items():
        if None in d["U"] or None in d["V"]:
            raise RuntimeError("词值缺口 (pid=%s)" % pid)
        if not (d["G1"] < G1_MAX):
            raise AssertionError("g1 闭式超阈 pid=%s: %g" % (pid, d["G1"]))
        if not (d["G2"] < G2_MAX):
            raise AssertionError("g2 shuffle 超阈 pid=%s: %g" % (pid, d["G2"]))
    return gvals


def _qac(fr):
    """Fraction/int → acb（acb(Fraction) 不支持，num/den 显式除）。"""
    if isinstance(fr, Fraction):
        return acb(fr.numerator) / acb(fr.denominator)
    return acb(fr)


def _main():
    """验证跑：2 个测试点（非跨越：|1/v|>u、v<1），自检＋抽样闭式对照。"""
    pts = [("t0", Fraction(3, 10), Fraction(2, 7)),
           ("t1", Fraction(1, 5), Fraction(4, 13))]
    g = evaluate(pts)
    lines = ["06b GiNaC GPL 词求值器验证（Digits=%d）" % DIGITS, ""]
    ok = True
    for pid, u, v in pts:
        d = g[pid]
        lines.append("pid=%s u=%s v=%s" % (pid, u, v))
        lines.append("  G1=%.3e G2=%.3e  nU=%d nV=%d"
                     % (d["G1"], d["G2"], len(d["U"]), len(d["V"])))
        # 独立抽样：空词＝1；G(1/v;u)＝log(1-uv)（flint 侧复算）
        ctx.prec = 4 * DIGITS
        empty = d["U"][WORD_ID_U[()]]
        e0 = (empty - acb(1)).abs_upper()
        # log(1-uv)/log(1+uv)：flint 侧 acb 复算（Fraction 须 num/den 显式除）
        ref = (_qac(1 - u * v)).log()
        got = d["U"][WORD_ID_U[("1/v",)]]
        e1 = (got - ref).abs_upper()
        ref2 = (_qac(1 + u * v)).log()
        got2 = d["U"][WORD_ID_U[("-1/v",)]]
        e2 = (got2 - ref2).abs_upper()
        # G(0,1/v;u) = -Li2(uv)：flint 端级数 Σ (uv)^k/k² 复算
        zc = _qac(u * v)
        s = acb(0)
        zk = acb(1)
        for k in range(1, 160):
            zk = zk * zc
            s = s + zk / (k * k)
        got3 = d["U"][WORD_ID_U[("0", "1/v")]]
        e3 = (got3 + s).abs_upper()
        lines.append("  empty=%.3e log(1-uv)=%.3e log(1+uv)=%.3e Li2sum=%.3e"
                     % (float(e0), float(e1), float(e2), float(e3)))
        for name, e in [("empty", e0), ("log(1-uv)", e1), ("log(1+uv)", e2),
                        ("Li2", e3)]:
            if not (float(e) < 1e-80):
                ok = False
                lines.append("  FAIL %s" % name)
    lines.append("")
    lines.append("VERDICT: %s" % ("PASS" if ok else "FAIL"))
    rep = os.path.join(OUT_DIR, "gpl_eval_report.txt")
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(rep, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("report: %s" % rep)
    return 0 if ok else 1


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.exit(_main())
