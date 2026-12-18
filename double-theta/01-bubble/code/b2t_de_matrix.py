#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""b2t_de_matrix.py —— 双 theta 无质量 bubble 两条线共用的数值 DE 驱动
（IBP-DE-CDE-PIPELINE 步骤 2.2／2.4／2.5）。

调用方＝各线的编号入口（薄封装，只传线名）：
  generic/02_numeric_de/0210_de_matrix.py   line="gen"（E1≠E2 全宇称，lsym 线交换对称 17 主积分）
  sym/10_bubble2theta_dia_de_matrix.py      line="sym"（E1==E2 对角折入，14 主积分）

机制（步骤 2.2「求导关系作为 IBP 等式」）：
- 主积分基已认证（各线 masters_t3.tsv，步骤 1 收口），本脚本不选基、不改 target。
- formal 导出把主积分作为 userMI 写进系统（id 1..n，kira 首 n 块＝定义方程），
  本脚本用 RR 的 preferred basis 强制它们：`define-family master` 最先定义
  （先定义＝最后消元＝优先存活），master.eqns 逐条 master[i]*(1) B[i]*(-1)。
- 对每个主积分 m 与变量 v，导数展开脚本（gen 0201／sym 08）的 ds[] 给出
  dJ_m/dv = Σ_k c_k J_k（c_k∈Q[i]，数值点代入后的精确有理系数）。把「求导后函数」
  定义为独立积分符号 DV，实虚部拆两条实等式（RR 只认有理数）：
      DV[2d-1]*(1) + Σ B_k*(-Re a_k) = 0
      DV[2d]  *(1) + Σ B_k*(-Im a_k) = 0
  其中 a_k = c_k·I^{phase[k]}（J 框架 → Kira 框架，约定 J[id] == I^phase[id]·B[id]）。
  DV 序号写成两指标 base-99 名 DV[d1,d2]（RR 族索引值上限 99，DV 数超限），
  与积分名的 B[d1,d2,d3] 同一编码口径。
- target 只取 CO[DV,*]；读回 CO[DV, master@j] = (α_j, β_j)，
  J 框架 DE 系数 Ω_{mj} = (α_j + i β_j)·I^{-phase[j]}。
- 闭环判据（步骤 2.4）：n×3 个 (主积分,变量) 全部有 CO 行、且列全部落在 master 基内；
  出现非 master 列＝包络不足（回步骤 1 口径外扩 Δ 重跑），硬失败。
- scaling 检查（步骤 2.5）：Σ_v v·Ω^v == diag(deg_i)，deg_i 由各线标度次数脚本
  （gen 0211／sym 09，包内 dsLoopTopologyDegree，权重 {1,1,1}）给出，运动学取数值点
  （证书范围＝exactPoint）。

纯数值：三个运动学变量全部 set（系统即数值点系统），故用 reconstruct0（0 个重构变量，
不需要冗余符号、不用 FireFly）。

输入（各线路径见 LINES）：
  <stage>/userSystem/ibp.kira, integral_map.tsv, usermi_map.tsv, ratracer_set.txt,
  <stage>/dsibp-export-manifest.wl（integralPhaseRules）, <stage>/work/deriv.tsv
  （deriv.tsv 缺失或早于 deriv_input.txt 时本脚本自动调用导数展开脚本生成）
输出（<out>/）：
  de_matrices.tsv   Ω^{v}（J 框架，复有理）＋基表＋迹＋秩
  euler_check.tsv   scaling 关系残差与判定
  de_report.txt     规模、RR 用时、闭环判定
  RR 输入与原始输出留在 <stage>/work/（git 忽略），不复制进 <out>/
环境变量：B2T_DE_STAGE（导出 stage 名）、B2T_DE_OUT（输出目录）、
  B2T_MASTERS_TSV／B2T_DEGREES_TSV（换基表／次数表，步骤 3 指向 dlog 基）、
  B2T_RATRACER_THREADS（缺省 16）、B2T_RATRACER_TIMEOUT（缺省 14400 s）。
  B2T_PROBE_DIM 不在本脚本读，但会随环境传给导数展开脚本——换 dim 时
  导出（0200/07）、次数（0211/09）、导数（0201/08）三处必须同口径。
注意：独占判定——WSL 内已有 ≥4 个 ratracer 或 MemAvailable<24GiB 时让行；
  结束后清理本脚本自己的 job 目录（先列体积再删）。"""

import os
import re
import subprocess
import sys
import time
from fractions import Fraction

PROJECT_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                             "..", ".."))

# ---------- 两线配置（唯一差异处） ----------
LINES = {
    "gen": dict(
        tag="0210",
        stage_default="02_de_lsde",
        masters=os.path.join("reduction", "bubble", "generic", "masters_t3.tsv"),
        degrees=os.path.join("reduction", "bubble", "generic", "scale_degrees.tsv"),
        out=os.path.join("reduction", "bubble", "generic", "de"),
        deriv_vars=("ss11", "P1", "P2"),
        point_vars=("ip1", "ip2", "dsc3"),
        # Euler 算符各变量的数值：ss11=dsc3、Pj=-I*ipj
        euler_vals=lambda pt: {"ss11": (pt["dsc3"], Fraction(0)),
                               "P1": (Fraction(0), -pt["ip1"]),
                               "P2": (Fraction(0), -pt["ip2"])},
        wsl_prefix="gendee_",
        deriv_script=os.path.join("bubble", "code", "generic", "02_numeric_de",
                                  "run_0201_deriv.wl"),
        deriv_env={"B2T_EGEN": "1", "B2T_PARITY": "none", "B2T_SYM": "linesym"},
        title="general（E1!=E2）双 theta 无质量 bubble",
        point_note="ss11=%(dsc3)s, P1=-I*%(ip1)s, P2=-I*%(ip2)s",
    ),
    "sym": dict(
        tag="10dia",
        stage_default="07_de_de",
        masters=os.path.join("reduction", "bubble", "symbubble", "masters_t3.tsv"),
        degrees=os.path.join("reduction", "bubble", "symbubble", "scale_degrees.tsv"),
        out=os.path.join("reduction", "bubble", "symbubble", "de"),
        deriv_vars=("ss11", "E1", "E2"),
        point_vars=("ie1", "ie2", "dsc3"),
        euler_vals=lambda pt: {"ss11": (pt["dsc3"], Fraction(0)),
                               "E1": (Fraction(0), -pt["ie1"]),
                               "E2": (Fraction(0), -pt["ie2"])},
        wsl_prefix="symdee_",
        deriv_script=os.path.join("bubble", "code", "sym", "run_08_deriv.wl"),
        deriv_env={},
        title="sym（E1==E2 对角折入）双 theta 无质量 bubble",
        point_note="ss11=%(dsc3)s, E1=-I*%(ie1)s, E2=-I*%(ie2)s",
    ),
}

DIGIT_BASE = 99
WSL_ROOT = "/root/000_working_space/dSibpCDE/reduction"
THREADS = int(os.environ.get("B2T_RATRACER_THREADS", "16"))
TIMEOUT = int(os.environ.get("B2T_RATRACER_TIMEOUT", "14400"))
CZERO = (Fraction(0), Fraction(0))


def _override(env_name, default_rel):
    """基表／次数表路径：环境变量优先（绝对路径原样，相对路径按项目根解析）。

    步骤 3 换 dlog 基时用 B2T_MASTERS_TSV/B2T_DEGREES_TSV 指向新表，
    与 0200/0211（gen）、07/09（sym）的同名旋钮口径一致。"""
    val = os.environ.get(env_name, "")
    if not val:
        return os.path.join(PROJECT_ROOT, default_rel)
    return val if os.path.isabs(val) else os.path.join(PROJECT_ROOT, val)


class Run:
    """一次运行的线配置与路径（避免到处传 cfg/路径）。"""

    def __init__(self, line):
        if line not in LINES:
            raise RuntimeError("未知线名 %s（可选 %s）" % (line, sorted(LINES)))
        self.line = line
        self.cfg = LINES[line]
        self.tag = self.cfg["tag"]
        self.stage = os.environ.get("B2T_DE_STAGE", self.cfg["stage_default"])
        self.stage_dir = os.path.join(PROJECT_ROOT, "bubble", "tmp_results", self.stage)
        self.work = os.path.join(self.stage_dir, "work")
        out = os.environ.get("B2T_DE_OUT", "")
        self.out_dir = out if os.path.isabs(out) else \
            os.path.join(PROJECT_ROOT, out or self.cfg["out"])
        self.masters_tsv = _override("B2T_MASTERS_TSV", self.cfg["masters"])
        self.degrees_tsv = _override("B2T_DEGREES_TSV", self.cfg["degrees"])
        self.deriv_tsv = os.path.join(self.work, "deriv.tsv")
        self.wsl_job = self.cfg["wsl_prefix"] + re.sub(r"[^A-Za-z0-9_.-]+", "_", self.stage)
        self.deriv_vars = self.cfg["deriv_vars"]

    def log(self, msg):
        print("[%s] %s" % (self.tag, msg))


# ---------- 小工具：base-99 指标名、复有理、RR 表达式求值 ----------
def id_name(i):
    """积分 id -> ratracer 名 B[d1,d2,d3]（base-99；RR 单指标上限 99）。"""
    return "B[%d,%d,%d]" % _digits99(i)


def dv_name(i):
    """DV 序号 -> ratracer 名 DV[d1,d2]（同 base-99：DV 数超过单指标上限 99）。"""
    d1, d2, d3 = _digits99(i)
    if d3 != 1:
        raise RuntimeError("DV 序号 %d 超出两指标 base-99 容量" % i)
    return "DV[%d,%d]" % (d1, d2)


def _digits99(i):
    r = i - 1
    d1 = r % DIGIT_BASE + 1
    r //= DIGIT_BASE
    d2 = r % DIGIT_BASE + 1
    return d1, d2, r // DIGIT_BASE + 1


def dv_index(name):
    """DV[d1,d2] -> 序号（base-99 反解）。"""
    d1, d2 = (int(x) for x in re.fullmatch(r"DV\[(\d+),(\d+)\]", name).groups())
    return (d2 - 1) * DIGIT_BASE + (d1 - 1) + 1


def norm(s):
    return re.sub(r"\s+", "", s)


def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cdiv(x, y):
    den = y[0] * y[0] + y[1] * y[1]
    return ((x[0] * y[0] + x[1] * y[1]) / den, (x[1] * y[0] - x[0] * y[1]) / den)


def kirafy(c, p):
    """J 框架系数 c 乘 I^p（p∈{0,1}）-> Kira 框架系数。"""
    return c if p == 0 else (-c[1], c[0])


def unkirafy(c, p):
    """Kira 框架系数乘 I^{-p} -> J 框架系数（p=1 时乘 -i：(a,b)->(b,-a)）。"""
    return c if p == 0 else (c[1], -c[0])


def fmt(c):
    """复有理 -> Wolfram 可解析字符串。"""
    if c[1] == 0:
        return str(c[0])
    if c[0] == 0:
        return "%s*I" % c[1]
    return "(%s + %s*I)" % (c[0], c[1])


def eval_rr_expr(expr):
    """求值 ratracer reconstruct 输出里的有理表达式（纯有理数：+ - * / ^ 与括号）。"""
    tokens = re.findall(r"\d+/\d+|\d+|[A-Za-z_][A-Za-z_0-9]*|[()+\-*/^]",
                        expr.replace(" ", ""))
    pos = [0]

    def peek():
        return tokens[pos[0]] if pos[0] < len(tokens) else None

    def take():
        tok = tokens[pos[0]]
        pos[0] += 1
        return tok

    def p_expr():
        val = p_term()
        while peek() in ("+", "-"):
            op = take()
            rhs = p_term()
            val = val + rhs if op == "+" else val - rhs
        return val

    def p_term():
        val = p_power()
        while peek() in ("*", "/"):
            op = take()
            rhs = p_power()
            val = val * rhs if op == "*" else val / rhs
        return val

    def p_power():
        val = p_factor()
        while peek() == "^":
            take()
            sign = 1
            if peek() in ("+", "-"):
                if take() == "-":
                    sign = -1
            if peek() == "(":
                take()
                if peek() in ("+", "-"):
                    if take() == "-":
                        sign = -sign
                tok = take()
                if not tok.isdigit() or take() != ")":
                    raise ValueError("幂指数须为整数: %s" % expr)
            else:
                tok = take()
                if not tok.isdigit():
                    raise ValueError("幂指数须为整数: %s" % expr)
            val = val ** (sign * int(tok))
        return val

    def p_factor():
        tok = peek()
        if tok == "-":
            take()
            return -p_factor()
        if tok == "+":
            take()
            return p_factor()
        if tok == "(":
            take()
            val = p_expr()
            if take() != ")":
                raise ValueError("括号不匹配: %s" % expr)
            return val
        take()
        if tok is None:
            raise ValueError("表达式意外结束: %s" % expr)
        if "/" in tok:
            num, den = tok.split("/")
            return Fraction(int(num), int(den))
        if tok.isdigit():
            return Fraction(int(tok))
        raise ValueError("未知记号 %s（应全部数值化）: %s" % (tok, expr))

    val = p_expr()
    if pos[0] != len(tokens):
        raise ValueError("表达式尾部残留: %s" % expr)
    return val


def vec_rank(vectors):
    """复有理向量组的秩（逐主元消去）。"""
    basis = []
    for v in vectors:
        w = list(v)
        for piv, bv in basis:
            if w[piv] != CZERO:
                f = cdiv(w[piv], bv[piv])
                w = [cadd(x, cmul((-f[0], -f[1]), y)) for x, y in zip(w, bv)]
        nz = next((i for i, x in enumerate(w) if x != CZERO), None)
        if nz is not None:
            basis.append((nz, w))
    return len(basis)


def to_mount(win_path):
    return "/mnt/f" + win_path.replace("F:", "").replace("\\", "/")


def wsl(cmd, **kw):
    return subprocess.run(["wsl.exe", "bash", "-lc", cmd], capture_output=True,
                          text=True, encoding="utf-8", errors="replace", **kw)


# ---------- 主积分表 ----------
def read_masters(path):
    """masters_t3.tsv -> (规范 J 键列表, flat 编号列表)，按 flat 升序（认证次序）。"""
    rows = [r for r in ([c.strip('"') for c in ln.rstrip("\n").split("\t")]
                        for ln in open(path, encoding="utf-8"))
            if len(r) >= 4 and r[1].isdigit()]
    rows.sort(key=lambda r: int(r[1]))
    return [norm(r[0]) for r in rows], [int(r[1]) for r in rows]


# ---------- stage 数据 ----------
def load_stage(run):
    """读 formal 导出：主积分基（含 userMI 成员与相位核对）、jkey->id/B 名、相位、数值点。"""
    for p in (run.masters_tsv, run.degrees_tsv,
              os.path.join(run.stage_dir, "integral_map.tsv"),
              os.path.join(run.stage_dir, "usermi_map.tsv"),
              os.path.join(run.stage_dir, "ratracer_set.txt"),
              os.path.join(run.stage_dir, "dsibp-export-manifest.wl"),
              os.path.join(run.stage_dir, "userSystem", "ibp.kira")):
        if not os.path.exists(p):
            raise RuntimeError("缺输入文件：%s" % p)

    master_keys, master_flats = read_masters(run.masters_tsv)

    jkey_to_id, id_to_bname = {}, {}
    for ln in open(os.path.join(run.stage_dir, "integral_map.tsv"), encoding="utf-8"):
        c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
        if len(c) < 4 or not c[0].isdigit():
            continue
        i = int(c[0])
        if c[1] != id_name(i):
            raise RuntimeError("integral_map B 名与 base-99 重算不符：id %d -> %s" % (i, c[1]))
        id_to_bname[i] = c[1]
        jkey_to_id[norm(c[3])] = i

    text = open(os.path.join(run.stage_dir, "dsibp-export-manifest.wl"),
                encoding="utf-8").read()
    i0 = text.find('"integralPhaseRules"')
    if i0 < 0:
        raise RuntimeError("manifest 缺 integralPhaseRules")
    m = re.search(r"\{(.*?)\}", text[i0:i0 + 400000], re.S)
    phases = {int(a): int(b) for a, b in re.findall(r"(\d+)\s*->\s*([01])", m.group(1))}

    # userMI 定义：master i（=id i）与其成员积分；本纪元认证主积分都是单积分，
    # 成员唯一、系数 1；userMI 相位必须与成员相位一致（否则 J 框架记账不自洽）。
    um_rows = [[x.strip('"') for x in ln.rstrip("\n").split("\t")]
               for ln in open(os.path.join(run.stage_dir, "usermi_map.tsv"), encoding="utf-8")]
    um_rows = [r for r in um_rows if len(r) >= 7 and r[1].isdigit()]
    um_rows.sort(key=lambda r: int(r[1]))
    if len(um_rows) != len(master_keys):
        raise RuntimeError("userMI 行数 %d ≠ 主积分 %d" % (len(um_rows), len(master_keys)))
    members = []
    for r in um_rows:
        i = int(r[1])
        cells = [(r[k], r[k + 1], norm(r[k + 2])) for k in range(4, len(r), 3)]
        if len(cells) != 1 or cells[0][0] != "1":
            raise RuntimeError("master %d 不是单成员单位系数：%s（本脚本只支持单积分主积分）"
                               % (i, cells))
        if cells[0][2] != master_keys[i - 1]:
            raise RuntimeError("master %d 的 J 键与认证基不一致：%s vs %s"
                               % (i, cells[0][2], master_keys[i - 1]))
        mid = jkey_to_id.get(cells[0][2])
        if mid is None:
            raise RuntimeError("master %d 的成员 J 键不在积分表：%s" % (i, cells[0][2]))
        if phases.get(i, 0) != phases.get(mid, 0):
            raise RuntimeError("master %d 相位 %s 与成员 id %d 相位 %s 不一致"
                               % (i, phases.get(i), mid, phases.get(mid)))
        members.append(mid)

    set_text = open(os.path.join(run.stage_dir, "ratracer_set.txt"), encoding="utf-8").read()
    point = {k: Fraction(v) for k, v in re.findall(r"set (\S+) (\S+)", set_text)}
    if set(point) != set(run.cfg["point_vars"]):
        raise RuntimeError("数值点变量应为 %s，实得 %s"
                           % (sorted(run.cfg["point_vars"]), sorted(point)))

    degrees = {}
    for ln in open(run.degrees_tsv, encoding="utf-8"):
        c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
        if len(c) >= 4 and c[0].isdigit():
            degrees[norm(c[1])] = Fraction(c[3])
    missing = [k for k in master_keys if k not in degrees]
    if missing:
        raise RuntimeError("标度次数表缺 %d 个主积分（先跑次数脚本）：%s"
                           % (len(missing), missing[:3]))

    return dict(master_keys=master_keys, master_flats=master_flats, members=members,
                jkey_to_id=jkey_to_id, id_to_bname=id_to_bname, phases=phases,
                point=point, degrees=degrees)


# ---------- 导数关系展开（ds[]，缺失或过期时自动跑） ----------
def ensure_derivatives(run, st):
    """写 deriv_input.txt（主积分 J 键）并调用本线导数脚本，读回 deriv.tsv。"""
    os.makedirs(run.work, exist_ok=True)
    inp = os.path.join(run.work, "deriv_input.txt")
    with open(inp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(st["master_keys"]) + "\n")
    need = (not os.path.exists(run.deriv_tsv)
            or os.path.getmtime(run.deriv_tsv) < os.path.getmtime(inp))
    if need:
        script = os.path.join(PROJECT_ROOT, run.cfg["deriv_script"])
        if not os.path.exists(script):
            raise RuntimeError("缺导数展开脚本：%s" % script)
        env = dict(os.environ, **run.cfg["deriv_env"],
                   B2T_DERIV_INPUT=inp, B2T_DERIV_TSV=run.deriv_tsv)
        run.log("调用导数展开脚本 %s ..." % run.cfg["deriv_script"])
        log = os.path.join(run.work, "derivatives_run.log")
        with open(log, "w", encoding="utf-8", newline="\n") as fh:
            proc = subprocess.run(["wolframscript", "-file", script], env=env,
                                  stdout=fh, stderr=subprocess.STDOUT, text=True,
                                  encoding="utf-8", errors="replace", timeout=3600)
        if proc.returncode != 0 or not os.path.exists(run.deriv_tsv):
            raise RuntimeError("导数展开失败（rc=%s），见 %s" % (proc.returncode, log))
    else:
        run.log("复用既有 deriv.tsv")

    deriv = {}
    for ln in open(run.deriv_tsv, encoding="utf-8"):
        c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
        if len(c) < 7:
            continue
        idx, var, jdesc, _sym, re_s, im_s, status = c[:7]
        i = int(idx)
        if not 1 <= i <= len(st["master_keys"]):
            raise RuntimeError("deriv.tsv 主积分下标 %d 越界（换基后未重跑？）" % i)
        if status != "ok":
            raise RuntimeError("d/d%s master%d 展开异常（%s）" % (var, i, status))
        if jdesc == "ZERO":
            continue
        deriv.setdefault((i, var), []).append(
            ((Fraction(re_s), Fraction(im_s)), norm(jdesc)))
    return deriv


# ---------- RR 输入 ----------
def write_inputs(run, st, deriv):
    """probe.eqns（ibp.kira 改 B 名）＋master.eqns（强制主积分）＋deriv.eqns（DV）＋keep.txt。"""
    os.makedirs(run.work, exist_ok=True)
    os.makedirs(run.out_dir, exist_ok=True)

    eqn_lines, block = [], []

    def flush():
        if block:
            eqn_lines.extend(block)
            eqn_lines.append("")
            del block[:]

    kira = os.path.join(run.stage_dir, "userSystem", "ibp.kira")
    n_bad = 0
    for ln in open(kira, encoding="utf-8").read().split("\n"):
        s = ln.strip()
        if not s:
            flush()
            continue
        m = re.fullmatch(r"(\d+)\*\((.*)\)", s)
        if m is None:
            n_bad += 1
            continue
        block.append("%s*(%s)" % (id_name(int(m.group(1))), m.group(2)))
    flush()
    if n_bad:
        raise RuntimeError("ibp.kira 有 %d 行无法解析（格式变动？）" % n_bad)
    probe_eqns = os.path.join(run.work, "probe.eqns")
    with open(probe_eqns, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(eqn_lines))
    n_blocks = sum(1 for x in eqn_lines if not x)

    n = len(st["master_keys"])
    master_eqns = os.path.join(run.work, "master.eqns")
    with open(master_eqns, "w", encoding="utf-8", newline="\n") as fh:
        for i in range(1, n + 1):
            fh.write("master[%d]*(1)\n%s*(-1)\n\n" % (i, id_name(i)))

    dv_specs, lines = [], []
    d = 0
    for i in range(1, n + 1):
        for var in run.deriv_vars:
            d += 1
            acc = [{}, {}]
            for c, jk in deriv.get((i, var), []):
                k = st["jkey_to_id"].get(jk)
                if k is None:
                    raise RuntimeError("导数后代不在 stage 积分表（包络不足）：%s" % jk)
                a = kirafy(c, st["phases"].get(k, 0))
                b = st["id_to_bname"][k]
                for half in (0, 1):
                    if a[half] != 0:
                        acc[half][b] = acc[half].get(b, Fraction(0)) + a[half]
            # 导数恒为零时两条等式退化成 DV[k]*(1)＝0（DV 仍须进系统，keep 才认得）。
            for half in (0, 1):
                lines.append("%s*(1)\n" % dv_name(2 * d - 1 + half))
                for b in sorted(acc[half]):
                    lines.append("%s*(%s)\n" % (b, -acc[half][b]))
                lines.append("\n")
            dv_specs.append((2 * d - 1, 2 * d, i, var, bool(acc[0]), bool(acc[1])))
    deriv_eqns = os.path.join(run.work, "deriv.eqns")
    with open(deriv_eqns, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join(lines))
    keep = os.path.join(run.work, "keep.txt")
    with open(keep, "w", encoding="utf-8", newline="\n") as fh:
        for d1, d2, _i, _v, _hr, _hi in dv_specs:
            fh.write("CO[%s,*]\nCO[%s,*]\n" % (dv_name(d1), dv_name(d2)))
    run.log("probe.eqns 方程块 %d；master.eqns %d 条；DV target %d 个（%d 主积分×%d 变量×实虚）"
            % (n_blocks, n, len(dv_specs) * 2, n, len(run.deriv_vars)))
    return probe_eqns, master_eqns, deriv_eqns, keep, dv_specs


# ---------- ratracer ----------
def run_rr(run, st, probe_eqns, master_eqns, deriv_eqns, keep):
    out_win = os.path.join(run.work, "reconstruct_out.txt")
    li_win = os.path.join(run.work, "list_integrals.txt")
    if os.path.exists(out_win):
        os.remove(out_win)
    n_run = int((wsl("pgrep -c ratracer").stdout.strip() or "0"))
    mem_gib = int(wsl("sed -n 's/^MemAvailable:  *//p' /proc/meminfo").stdout.split()[0]) // 1048576
    if n_run >= 4 or mem_gib < 24:
        raise RuntimeError("WSL 资源不足让行（ratracer×%d、MemAvailable %dGiB）" % (n_run, mem_gib))
    pt = st["point"]
    sets = "".join("set %s %s " % (v, pt[v]) for v in run.cfg["point_vars"])
    cmd = ("cd %s/%s && ratracer %s"
           "define-family master --indices=1 define-family DV --indices=2 "
           "load-equations %s load-equations %s load-equations %s "
           "solve-equations "
           "choose-equation-outputs --family=DV --maxr=999 --maxs=999 --maxd=999 "
           "keep-outputs %s optimize finalize "
           "list-integrals --to=%s reconstruct0 --threads=%d --to=%s"
           % (WSL_ROOT, run.wsl_job, sets,
              to_mount(master_eqns), to_mount(probe_eqns), to_mount(deriv_eqns),
              to_mount(keep), to_mount(li_win), THREADS, to_mount(out_win)))
    wsl("mkdir -p %s/%s" % (WSL_ROOT, run.wsl_job))
    run.log("ratracer 运行中（reconstruct0，%d 线程，timeout %ds）..." % (THREADS, TIMEOUT))
    t0 = time.monotonic()
    proc = wsl(cmd, timeout=TIMEOUT)
    elapsed = time.monotonic() - t0
    with open(os.path.join(run.work, "ratracer_run.log"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("wallSeconds\t%.1f\nreturncode\t%d\nthreads\t%d\n\n== stdout ==\n%s\n"
                 "== stderr ==\n%s" % (elapsed, proc.returncode, THREADS,
                                       (proc.stdout or "")[-20000:], (proc.stderr or "")[-20000:]))
    if proc.returncode != 0 or not os.path.exists(out_win):
        raise RuntimeError("ratracer 失败（rc=%d），见 %s"
                           % (proc.returncode, os.path.join(run.work, "ratracer_run.log")))
    run.log("ratracer 用时 %.0f s" % elapsed)
    return elapsed


TOK = r"[A-Za-z_][A-Za-z_0-9]*(?:@\d+|\[[\d,]+\])"
CO_RE = re.compile(r"CO\[(%s),(%s)\]\s*=\s*\n?\s*([^;]+);" % (TOK, TOK))


def parse_de(run, text, st, dv_specs):
    """CO 输出 -> {(master下标, var): Ω 行（长 n 复有理，J 框架）}。"""
    n = len(st["master_keys"])
    master_bnames = {id_name(i): i for i in range(1, n + 1)}

    def resolve(tok):
        m = re.fullmatch(r"master(?:@(\d+)|\[(\d+)\])", tok)
        if m:
            return ("master", int(m.group(1) or m.group(2)))
        if re.fullmatch(r"DV\[\d+,\d+\]", tok):
            return ("dv", dv_index(tok))
        m = re.fullmatch(r"DV@(\d+)", tok)
        if m:
            return ("dv", int(m.group(1)))
        if tok in master_bnames:
            return ("master", master_bnames[tok])
        return ("other", tok)

    co_by_dv, nonmaster = {}, []
    for m in CO_RE.finditer(text):
        tgt, col = resolve(m.group(1)), resolve(m.group(2))
        if tgt[0] != "dv":
            continue
        if col[0] != "master":
            nonmaster.append((m.group(1), m.group(2)))
            continue
        val = eval_rr_expr(m.group(3))
        slot = co_by_dv.setdefault(tgt[1], {})
        slot[col[1]] = cadd(slot.get(col[1], CZERO), (val, Fraction(0)))
    if nonmaster:
        cols = sorted({c for _t, c in nonmaster})
        raise RuntimeError("闭环破坏：%d 个 CO 列不在 %d 主积分基内（列 %s）——包络不足，"
                           "回步骤 1 口径外扩 Δ 重跑" % (len(nonmaster), n, cols[:6]))
    if not co_by_dv:
        raise RuntimeError("CO 输出解析为空（记号/keep 模式不匹配？）")

    out = {}
    for d1, d2, i, var, has_re, has_im in dv_specs:
        row = [CZERO] * n
        for half, d in ((0, d1), (1, d2)):
            cols = co_by_dv.get(d, {})
            if not cols and (has_re if half == 0 else has_im):
                raise RuntimeError("DV[%d]（master%d d/d%s）无 CO 行" % (d, i, var))
            for j, (val, _im) in cols.items():
                row[j - 1] = cadd(row[j - 1], (val, Fraction(0)) if half == 0
                                  else (Fraction(0), val))
        out[(i, var)] = [unkirafy(c, st["phases"].get(j + 1, 0)) for j, c in enumerate(row)]
    return out


def assemble(run, co_rows, st):
    n = len(st["master_keys"])
    omegas = {v: [[CZERO] * n for _ in range(n)] for v in run.deriv_vars}
    for (i, var), row in co_rows.items():
        omegas[var][i - 1] = row
    return omegas


def euler(run, omegas, st):
    """Σ_v v·Ω^v - diag(deg) 的最大分量绝对值（证书范围＝exactPoint）。"""
    n = len(st["master_keys"])
    vals = run.cfg["euler_vals"](st["point"])
    resid_re = resid_im = Fraction(0)
    for i in range(n):
        for j in range(n):
            acc = CZERO
            for v in run.deriv_vars:
                acc = cadd(acc, cmul(vals[v], omegas[v][i][j]))
            if i == j:
                acc = (acc[0] - st["degrees"][st["master_keys"][i]], acc[1])
            resid_re = max(resid_re, abs(acc[0]))
            resid_im = max(resid_im, abs(acc[1]))
    return (resid_re, resid_im), vals


def main(line):
    t_start = time.time()
    run = Run(line)
    st = load_stage(run)
    n = len(st["master_keys"])
    run.log("line=%s stage=%s；主积分 %d；积分表 %d 条；相位非零 %d"
            % (line, run.stage, n, len(st["id_to_bname"]), sum(st["phases"].values())))
    deriv = ensure_derivatives(run, st)
    run.log("ds 展开：%d 个 (主积分,变量) 非零，共 %d 项"
            % (len(deriv), sum(len(v) for v in deriv.values())))

    probe_eqns, master_eqns, deriv_eqns, keep, dv_specs = write_inputs(run, st, deriv)
    rr_seconds = run_rr(run, st, probe_eqns, master_eqns, deriv_eqns, keep)
    text = open(os.path.join(run.work, "reconstruct_out.txt"), encoding="utf-8").read()
    co_rows = parse_de(run, text, st, dv_specs)
    run.log("闭环 OK：%d 个 (主积分,变量) 全部约回 %d 主积分基" % (len(co_rows), n))
    omegas = assemble(run, co_rows, st)
    resid, vals = euler(run, omegas, st)
    run.log("Euler 残差 max|Re|=%s max|Im|=%s -> %s"
            % (resid[0], resid[1], "PASS" if resid == CZERO else "FAIL"))

    # ---- 落盘 ----
    pt = st["point"]
    out_path = os.path.join(run.out_dir, "de_matrices.tsv")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# %s：%d 主积分数值 DE（J 框架）\n" % (run.cfg["title"], n))
        fh.write("# stage\t%s\n# 数值点\t%s\n" % (run.stage, run.cfg["point_note"] % pt))
        fh.write("# 机制\t求导关系入 IBP（DV 对象）＋preferred basis 强制认证主积分；"
                 "Ω_{mj}=(α+iβ)I^{-phase_j}\n")
        fh.write("nBasis\t%d\n" % n)
        for i, k in enumerate(st["master_keys"]):
            fh.write("basis\t%d\t%s\t%s\t%s\t%s\n"
                     % (i + 1, k, id_name(i + 1), st["master_flats"][i], st["degrees"][k]))
        for var in run.deriv_vars:
            fh.write("omega\t%s\n" % var)
            for row in omegas[var]:
                fh.write("row\t" + "\t".join(fmt(c) for c in row) + "\n")
            tr = CZERO
            for i in range(n):
                tr = cadd(tr, omegas[var][i][i])
            fh.write("trace_%s\t%s\n" % (var, fmt(tr)))
            fh.write("rank_%s\t%d\n" % (var, vec_rank([tuple(r) for r in zip(*omegas[var])])))

    euler_path = os.path.join(run.out_dir, "euler_check.tsv")
    with open(euler_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("relation\t%s == diag(degree)\n"
                 % " + ".join("%s*Om^%s" % (v, v) for v in run.deriv_vars))
        fh.write("certificateScope\texactPoint\n")
        for v in run.deriv_vars:
            fh.write("variable\t%s\t%s\n" % (v, fmt(vals[v])))
        fh.write("degreeSource\t%s (dSIBP dsLoopTopologyDegree, weights {1,1,1})\n"
                 % run.cfg["degrees"].replace(os.sep, "/"))
        for i, k in enumerate(st["master_keys"]):
            fh.write("degree\t%d\t%s\n" % (i + 1, st["degrees"][k]))
        fh.write("matrixResidualMaxAbsRe\t%s\n" % resid[0])
        fh.write("matrixResidualMaxAbsIm\t%s\n" % resid[1])
        fh.write("status\t%s\n" % ("pass" if resid == CZERO else "fail"))

    report = os.path.join(run.out_dir, "de_report.txt")
    with open(report, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("line\t%s\n" % line)
        fh.write("stage\t%s\n" % run.stage)
        fh.write("nBasis\t%d\n" % n)
        fh.write("derivativeVariables\t%s\n" % ",".join(run.deriv_vars))
        fh.write("dvTargets\t%d\n" % (2 * len(dv_specs)))
        fh.write("derivPairsNonzero\t%d\n" % len(deriv))
        fh.write("derivTerms\t%d\n" % sum(len(v) for v in deriv.values()))
        fh.write("ratracerSeconds\t%.0f\n" % rr_seconds)
        fh.write("ratracerThreads\t%d\n" % THREADS)
        fh.write("reconstructVerb\treconstruct0\n")
        fh.write("closureQ\t1\n")
        fh.write("eulerResidualRe\t%s\n" % resid[0])
        fh.write("eulerResidualIm\t%s\n" % resid[1])
        fh.write("eulerStatus\t%s\n" % ("pass" if resid == CZERO else "fail"))
        fh.write("totalSeconds\t%.0f\n" % (time.time() - t_start))

    # ---- 清理 WSL job（先列体积再删） ----
    du = wsl("if [ -d %s/%s ]; then du -sh %s/%s; fi"
             % (WSL_ROOT, run.wsl_job, WSL_ROOT, run.wsl_job))
    run.log("清理 WSL job：%s" % (du.stdout.strip() or "（不存在）"))
    wsl("rm -rf -- %s/%s" % (WSL_ROOT, run.wsl_job))
    run.log("矩阵: %s\n[%s] Euler: %s\n[%s] 报告: %s"
            % (out_path, run.tag, euler_path, run.tag, report))
    return 0 if resid == CZERO else 2


def cli(line):
    try:
        return main(line)
    except RuntimeError as exc:
        print("[%s] 失败：%s" % (LINES.get(line, {}).get("tag", "de"), exc))
        return 1
