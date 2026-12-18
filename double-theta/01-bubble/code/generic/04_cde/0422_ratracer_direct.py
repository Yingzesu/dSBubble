# -*- coding: utf-8 -*-
"""0422_ratracer_direct.py —— 直接路线第三步：RR 求解并符号重构 CO[DV, U]。

系统＝defn.eqns（17 条 U 基定义，B 框架实系数多项式）
    ＋ stage probe.eqns（IBP 主体，a[-1,3]×b[-4,9] 包络）
    ＋ dv2.eqns（102 条 DV＝d(U^B)/dv_backend 实虚拆分）。
U 家族最先 define-family（最晚消元、优先存活），DV 家族次之；只以 DV 为
target（keep2.txt）；无 set（dsc3/ip1/ip2 全自由）→ reconstruct（FireFly
自由变量符号重构；reconstruct0 只配全 set 数值系统，0400 先例），
得 Ξ^v_{uj}＝CO[DV(实半), U[j]]（虚半按 dv2_map 全为零，解析并断言）。

输出（directu_<stage>/）：
  reconstruct_out.txt  RR 原始输出（Windows 侧回收）
  list_integrals.txt   RR 积分清单
  ratracer_run.log     运行日志（耗时/rc/stdout 摘要）
  co2_table.tsv        uName, var, half, j, coeff（RR 语法有理式，0423 用）
闭环断言：CO 目标全为 DV；列全在 U[1..17]；非零块必有 CO 行；零块不得有非零行。
做完清理 WSL job 目录（先 du -sh 列体积）。"""
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from b2t_de_matrix import (WSL_ROOT, THREADS, TIMEOUT, wsl, to_mount,
                           CO_RE, PROJECT_ROOT)  # noqa: E402

STAGE = os.environ.get("B2T_DE_STAGE", "02_de_lsde")
TMP = os.path.join(PROJECT_ROOT, "bubble", "tmp_results")
DIR = os.path.join(TMP, "directu_" + STAGE)
JOB = "directu_" + STAGE
PROBE = os.path.join(TMP, STAGE, "work", "probe.eqns")


def die(msg):
    raise SystemExit("[0422] " + msg)


for p in (os.path.join(DIR, "defn.eqns"), os.path.join(DIR, "dv2.eqns"),
          os.path.join(DIR, "keep2.txt"), os.path.join(DIR, "dv2_map.tsv"), PROBE):
    if not os.path.exists(p):
        die("缺输入文件：%s" % p)

# dv2_map：k -> dvname,(uName,var,half,isZero)
dvinfo = {}
for ln in open(os.path.join(DIR, "dv2_map.tsv"), encoding="utf-8").read().splitlines()[1:]:
    c = ln.split("\t")
    if len(c) == 6:
        dvinfo[c[1]] = (c[2], c[3], int(c[4]), c[5] == "True")
if len(dvinfo) != 102:
    die("dv2_map 行数 %d != 102" % len(dvinfo))

out_win = os.path.join(DIR, "reconstruct_out.txt")
li_win = os.path.join(DIR, "list_integrals.txt")
if os.path.exists(out_win):
    os.remove(out_win)

n_run = int((wsl("pgrep -c ratracer").stdout.strip() or "0"))
# wsl.exe 会吃掉转发命令里的引号（sed 's/..' 不可用），改用无引号 grep 在 Python 侧解析
mem_line = wsl("grep MemAvailable /proc/meminfo").stdout
m_mem = re.search(r"MemAvailable:\s+(\d+)", mem_line)
if m_mem is None:
    die("无法读取 WSL MemAvailable：%r" % mem_line[:80])
mem_gib = int(m_mem.group(1)) // 1048576
if n_run >= 4 or mem_gib < 24:
    die("WSL 资源不足让行（ratracer×%d、MemAvailable %dGiB）" % (n_run, mem_gib))

cmd = ("cd %s/%s && ratracer "
       "define-family U --indices=1 define-family DV --indices=2 "
       "load-equations %s load-equations %s load-equations %s "
       "solve-equations "
       "choose-equation-outputs --family=DV --maxr=999 --maxs=999 --maxd=999 "
       "keep-outputs %s optimize finalize "
       "list-integrals --to=%s reconstruct --threads=%d --to=%s"
       % (WSL_ROOT, JOB,
          to_mount(os.path.join(DIR, "defn.eqns")), to_mount(PROBE),
          to_mount(os.path.join(DIR, "dv2.eqns")),
          to_mount(os.path.join(DIR, "keep2.txt")),
          to_mount(li_win), THREADS, to_mount(out_win)))
wsl("rm -rf %s/%s; mkdir -p %s/%s" % (WSL_ROOT, JOB, WSL_ROOT, JOB))
print("[0422] ratracer 运行中（reconstruct 无 set，%d 线程，timeout %ds）..."
      % (THREADS, TIMEOUT))
t0 = time.monotonic()
proc = wsl(cmd, timeout=TIMEOUT)
elapsed = time.monotonic() - t0
with open(os.path.join(DIR, "ratracer_run.log"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("wallSeconds\t%.1f\nreturncode\t%d\nthreads\t%d\n\n== stdout ==\n%s\n"
             "== stderr ==\n%s"
             % (elapsed, proc.returncode, THREADS,
                (proc.stdout or "")[-20000:], (proc.stderr or "")[-20000:]))
if proc.returncode != 0 or not os.path.exists(out_win):
    die("ratracer 失败（rc=%s），见 %s"
        % (proc.returncode, os.path.join(DIR, "ratracer_run.log")))
print("[0422] ratracer 用时 %.0f s" % elapsed)

# ---- 解析 CO ----
text = open(out_win, encoding="utf-8").read()


def resolve_u(tok):
    m = re.fullmatch(r"U(?:@(\d+)|\[(\d+)\])", tok)
    return int(m.group(1) or m.group(2)) if m else None


co = {}
bad_tgt = []
nonu = []
for m in CO_RE.finditer(text):
    tgt, col, val = m.group(1), m.group(2), m.group(3).strip()
    if not re.fullmatch(r"DV\[\d+,\d+\]", tgt):
        bad_tgt.append(tgt)
        continue
    j = resolve_u(col)
    if j is None or not 1 <= j <= 17:
        nonu.append(col)
        continue
    val = re.sub(r"\s+", "", val)
    co.setdefault(tgt, {})[j] = val
if bad_tgt:
    die("CO 目标混入非 DV 名 %d 处：%s" % (len(bad_tgt), bad_tgt[:5]))
if nonu:
    die("闭环破坏：CO 列不在 U[1..17] 内 %d 处：%s" % (len(nonu), nonu[:5]))
if not co:
    die("CO 输出解析为空（记号/keep 模式不匹配？）")

# 按 dv2_map 的 k 序输出；零块只允许空/零 CO，非零块必须 17 列齐全来源
rows = []
missing = []
viol = []
for ln in open(os.path.join(DIR, "dv2_map.tsv"), encoding="utf-8").read().splitlines()[1:]:
    c = ln.split("\t")
    if len(c) != 6:
        continue
    _k, dvname, u_name, var, half, zq = c[0], c[1], c[2], c[3], int(c[4]), c[5] == "True"
    cols = co.pop(dvname, {})
    if zq:
        for j, val in cols.items():
            if val not in ("0", ""):
                viol.append((dvname, j, val))
        continue
    if not cols:
        missing.append((c[0], dvname, u_name, var, half))
        continue
    for j in sorted(cols):
        rows.append((u_name, var, half, j, cols[j]))

if viol:
    die("零块出现非零 CO 行 %d 处，首例 %s" % (len(viol), viol[0]))
if missing:
    die("非零块缺 CO 行 %d 处，首例 %s" % (len(missing), missing[0]))
if co:
    die("CO 中存在 dv2_map 外的 DV 名：%s" % sorted(co)[:5])

with open(os.path.join(DIR, "co2_table.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("uName\tvar\thalf\tj\tcoeff\n")
    for u_name, var, half, j, val in rows:
        fh.write("%s\t%s\t%d\t%d\t%s\n" % (u_name, var, half, j, val))

n_dv = len(set((r[0], r[1]) for r in rows))
n_zero = sum(1 for v in dvinfo.values() if v[3])
print("[0422] co2_table.tsv %d 行；覆盖 (u,var) %d/51；零块 %d（dv2_map 一致）"
      % (len(rows), n_dv, n_zero))

# ---- 清理 WSL job（先列体积）----
du = wsl("du -sh %s/%s 2>/dev/null | head -1" % (WSL_ROOT, JOB)).stdout.strip()
print("[0422] 清理 WSL job %s/%s（体积 %s）" % (WSL_ROOT, JOB, du or "?"))
wsl("rm -rf %s/%s" % (WSL_ROOT, JOB))
print("[0422] done")
