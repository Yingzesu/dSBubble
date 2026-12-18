# -*- coding: utf-8 -*-
"""0420_members_deriv.py —— 直接路线第一步（正式件，04_cde）。

对「单 theta 论文基 16 个 J± 成员＋3 个接触积分」跑 0201 导数引擎，
得到成员导数的符号展开（coeffSymbolic 在 ss11/P1/P2 + 探针符号上），
供 0421 在 Wolfram 端组装 dv2.eqns（DV 机制：求导像整体作为独立符号、
系数乘积法则、实虚拆分）。同时导出 bname/相位总表与成员清单给 Wolfram 用。

输出（OUT_DIR = 01-bubble/tmp_results/directu_<stage>/，git 忽略；核心产物归档
reduction/bubble/generic/cde_direct/）：
  deriv_members_input.txt  引擎输入（19 键，规范形）
  deriv_members.tsv        引擎输出（idx 1..16＝成员、17..19＝接触）
  deriv_members_run.log    引擎运行日志
  jbmap.tsv                全体积分 jkey -> bname, phase（dv2 后代查名用）
  members.tsv              16 成员：name, jkey, phase, bname, engIdx
  contacts.tsv             3 接触：name, jkey, phase, bname, engIdx
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from b2t_de_matrix import (PROJECT_ROOT, Run, load_stage, norm)  # noqa: E402

STAGE = os.environ.get("B2T_DE_STAGE", "02_de_lsde")
os.environ["B2T_DE_STAGE"] = STAGE
TMP = os.path.join(PROJECT_ROOT, "bubble", "tmp_results")
OUT_DIR = os.path.join(TMP, "directu_" + STAGE)
SPANMEM = os.path.join(TMP, "analytic_spanmem_" + STAGE, "members_symbolic.tsv")

CONTACT_NAMES = {"c11": 6, "c12": 10, "c22": 12}  # name -> master_keys 下标（id 7/11/13）

run = Run("gen")
st = load_stage(run)

# 16 成员（name, jkey, phase）：来自 0416 的解析展开清单
members = []
for ln in open(SPANMEM, encoding="utf-8"):
    c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
    if len(c) >= 5 and c[0] != "name":
        jk = norm(c[1])
        if st["jkey_to_id"].get(jk) is None:
            raise SystemExit("[0420] 成员 %s 的 J 键不在 stage 积分表：%s" % (c[0], jk))
        members.append((c[0], jk, int(c[3]), st["id_to_bname"][st["jkey_to_id"][jk]]))

# 3 接触（认证基 master 7/11/13 的 J 键，BDelta[i^{n-1}] 对象）
contacts = []
for nm, off in CONTACT_NAMES.items():
    jk = st["master_keys"][off]
    contacts.append((nm, jk, st["phases"].get(off + 1, 0),
                     st["id_to_bname"][st["jkey_to_id"][jk]]))
if [norm(st["master_keys"][o]) for o in CONTACT_NAMES.values()] != \
   [norm("J[{0},{{1},{1}},{}]"), norm("J[{0},{{1},{2}},{}]"), norm("J[{0},{{2},{2}},{}]")]:
    raise SystemExit("[0420] master 7/11/13 不是预期接触键，先核对 masters_t3")

os.makedirs(OUT_DIR, exist_ok=True)

inp = os.path.join(OUT_DIR, "deriv_members_input.txt")
with open(inp, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(jk for _n, jk, _p, _b in members + contacts) + "\n")

script = os.path.join(PROJECT_ROOT, run.cfg["deriv_script"])
tsv = os.path.join(OUT_DIR, "deriv_members.tsv")
env = dict(os.environ, **run.cfg["deriv_env"],
           B2T_DERIV_INPUT=inp, B2T_DERIV_TSV=tsv)
log = os.path.join(OUT_DIR, "deriv_members_run.log")
print("[0420] 调用导数引擎（19 键×3 变量）...")
with open(log, "w", encoding="utf-8", newline="\n") as fh:
    proc = subprocess.run(["wolframscript", "-file", script], env=env,
                          stdout=fh, stderr=subprocess.STDOUT, text=True,
                          encoding="utf-8", errors="replace", timeout=3600)
if proc.returncode != 0 or not os.path.exists(tsv):
    raise SystemExit("[0420] 导数引擎失败（rc=%s），见 %s" % (proc.returncode, log))

n_rows = sum(1 for _ in open(tsv, encoding="utf-8"))
print("[0420] deriv_members.tsv %d 行" % n_rows)

# 全体积分 jkey -> bname, phase（0421 查后代名与相位）
id_to_jkey = {}
for jk, i in st["jkey_to_id"].items():
    id_to_jkey.setdefault(i, jk)
with open(os.path.join(OUT_DIR, "jbmap.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("jkey\tbname\tphase\n")
    for i, bn in sorted(st["id_to_bname"].items()):
        fh.write("%s\t%s\t%d\n" % (id_to_jkey[i], bn, st["phases"].get(i, 0)))


with open(os.path.join(OUT_DIR, "members.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("name\tjkey\tphase\tbname\tengIdx\n")
    for k, (nm, jk, ph, bn) in enumerate(members, 1):
        fh.write("%s\t%s\t%d\t%s\t%d\n" % (nm, jk, ph, bn, k))
with open(os.path.join(OUT_DIR, "contacts.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("name\tjkey\tphase\tbname\tengIdx\n")
    for k, (nm, jk, ph, bn) in enumerate(contacts, len(members) + 1):
        fh.write("%s\t%s\t%d\t%s\t%d\n" % (nm, jk, ph, bn, k))
print("[0420] written: %s（成员 %d＋接触 %d）" % (OUT_DIR, len(members), len(contacts)))
