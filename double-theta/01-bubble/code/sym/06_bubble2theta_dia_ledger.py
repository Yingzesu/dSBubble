#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""06_bubble2theta_dia_ledger.py —— sym 线（E1==E2 对角折入 bubble）认证阶梯台账汇总

用途：从 01-bubble/tmp_results/ 的 05 认证产物与 04 导出摘要收集每台阶的包络、
SeedEnvelopeCut、积分/方程数、墙钟与四态计数，按 J 键对表基准 symd0 的漂移，
落盘三份归档产物到 reduction/bubble/symbubble/：
- envelope_ledger.tsv：24 台阶（外扩稳定性／cut 对照／四边收缩／中止）17 列台账；
- masters_t3.tsv：M_sym 确认步 symd9 的表观主积分清单（14 行，盒外列 0）；
- ex_saturation.tsv：symt1 包络上 target 盒 Ex=3..7 的饱和阶梯（主积分恒 14）。

口径（2026-10-31 新纪元；旧纪元 22 步台账、7 主积分与 13 行清单全部作废）：
- 认证一律 target 前置族序（05 的 system_tfirst.eqns：优先族 T 先定义、指标
  a1,a2,b1,n11,n12,b2,n21,n22,sector，族内按指标和升序），不强制主积分；
- 漂移＝盒内表观主积分 J 键集合与基准 symd0 比对（B 名/flat 跨台阶不通用）；
  盒外列在 target 前置下应恒为 0，非 0 即口径或系统有问题；
- 台阶由 01-bubble/test/sym_ladder.sh 逐档跑（04 导出＋05 认证），本脚本只汇总、
  不跑任何计算；重跑前须保证 tmp_results 里对应台阶产物在位（scratch 被清理后
  本脚本不可复跑，归档 tsv 是唯一耐久记录）；
- symt2（cut 14,6,14,6）用户 2026-10-31 裁定跑不动、导出前中止，无产物，登记
  ABORTED 行。

输入：01-bubble/tmp_results/{01_numeric_<stage>,box_work_<stage>}（04＋05 已跑完）。
输出：reduction/bubble/symbubble/{envelope_ledger.tsv,masters_t3.tsv,
      ex_saturation.tsv}＋stdout 摘要。
用法：python -X utf8 01-bubble/code/sym/06_bubble2theta_dia_ledger.py
"""

import os
import re
import sys

# 任务根＝本脚本上溯 3 级（01-bubble/code/sym/）；路径集中配置。
_TASK_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import P  # noqa: E402

PROJECT_ROOT = P("PROJECT_ROOT")
TMP = os.path.join(PROJECT_ROOT, "bubble", "tmp_results")
OUT_DIR = os.path.join(PROJECT_ROOT, "reduction", "bubble", "symbubble")

BASELINE = "symd0"        # 基准步（默认包络 a[-4,5]×b[-7,10]，cut A,6,A,6）
M_STAGE = "symd9"         # M_sym 确认步（a[0,5]×b[-3,7]，四态与 J 键同基准）
EX_STAGE = "symt1"        # Ex 饱和阶梯所在包络（a[-4,9]×b[-7,16]，cut 10,6,10,6）
EX_LADDER = [3, 4, 5, 6, 7]

# 台账清单（时间序）：symd0 基准 -> symd1/d2/d3 四边同缩 -> symd4/d5 撞墙 ->
# symx1/x2 外扩 -> symd6/d7 单边回退 -> symd8 撞墙 -> symd3c8/c10 cut 对照 ->
# symd9 M 确认 -> symd10 撞墙 -> symx3/symd3t10 cut 对照 -> symt1 Ex1/Ex3=10
# 饱和 -> symt2 中止 -> syme1/e2/e3 Ex=4 外扩 -> symh2/h1 cut=4 与 aMax 墙。
STAGES = ["symd0", "symd1", "symd2", "symd3", "symd4", "symd5", "symx1", "symx2",
          "symd6", "symd7", "symd8", "symd3c8", "symd3c10", "symd9", "symd10",
          "symx3", "symd3t10", "symt1", "symt2", "syme1", "syme2", "syme3",
          "symh2", "symh1"]

# 无产物台阶：(seedCut, aRange, bRange, status)
ABORTED = {
    "symt2": ("14,6,14,6", "[-4,9]", "[-7,16]",
              "ABORTED（用户 2026-10-31 裁定 cut 过大跑不动，导出前中止；非包失败）"),
}

# 台阶 -> box_work_<名> 的例外：symt1 的 box_work_symt1 被 Ex 阶梯最后一档（Ex=7）
# 覆盖，台账要的是该包络在 Ex=3（与其他台阶同盒）的那次认证。
STAGE_WORK = {"symt1": "symt1_ex3"}

# masters_t3.tsv 稳定性注记（证据＝ex_saturation.tsv 全档 14＋envelope_ledger 的
# symx1/x2/x3 双向外扩行；未列出的成员用 DEFAULT_STABILITY）。
DEFAULT_STABILITY = "in-box/stable（同上）"
STABILITY_NOTES = {
    "J[{0, 0}, {{0, 0, 0}, {0, 0, 0}}, {}]":
        "in-box/stable（Ex=3..7 全档、包络双向外扩全存活）",
    "J[{0}, {{1}, {1}}, {}]":
        "in-box/stable（同上；026 已按镜像轨道合并接触扇区，两 pack 各 1 槽）",
    "J[{0, 0}, {{0, 0, 0}, {5, 0, 0}}, {}]":
        "in-box/stable（Ex=3..7 全存活；EO 奇阶梯 b=1→3→5 在 5 饱和）",
    "J[{0, 0}, {{5, 0, 0}, {0, 0, 0}}, {}]":
        "in-box/stable（Ex=3..7 全存活；OE 奇阶梯 b=1→3→5 在 5 饱和）",
}

LEDGER_HEADER = ["stage", "seedCut", "aRange", "bRange", "targets", "mastersInBox",
                 "outBoxCols", "systemMasters", "reduced", "zeros", "broken",
                 "integrals", "equations", "exportWall", "rrWall", "drift", "status"]
REPORT_KEYS = ["targets", "mastersInBox", "outBoxCols", "systemMasters", "reduced",
               "zeros", "broken", "status"]


def read_report(work):
    """box_report.txt（key\\tvalue）-> 字典。"""
    rep = {}
    for ln in open(os.path.join(work, "box_report.txt"), encoding="utf-8"):
        c = ln.rstrip("\r\n").split("\t", 1)
        if len(c) == 2:
            rep[c[0]] = c[1]
    return rep


def read_summary(stage_dir):
    """04 的 summary.txt（单行 InputForm 关联）-> 需要的几个字段。"""
    text = open(os.path.join(stage_dir, "summary.txt"), encoding="utf-8").read()

    def grab_num(key):
        m = re.search(r'"%s" -> (\d+)' % key, text)
        return m.group(1) if m else "?"

    env = re.search(r'"envelope" -> \{\{(-?\d+), (-?\d+)\}, \{(-?\d+), (-?\d+)\}\}', text)
    cut = re.search(r'"seedFilters" -> "([^"]*)"', text)
    return {"integralCount": grab_num("integralCount"),
            "equationCount": grab_num("equationCount"),
            "exportWall": grab_num("wallSeconds"),
            "aRange": "[%s,%s]" % (env.group(1), env.group(2)) if env else "?",
            "bRange": "[%s,%s]" % (env.group(3), env.group(4)) if env else "?",
            "seedCut": cut.group(1) if cut else "?"}


def apparent_sets(work):
    """apparent_masters.tsv -> (盒内 J 键集合, 盒外 J 键集合, 全部行)。"""
    rows, in_j, out_j = [], set(), set()
    path = os.path.join(work, "apparent_masters.tsv")
    for ln in open(path, encoding="utf-8"):
        c = ln.rstrip("\r\n").split("\t")
        if c[0] == "flat":
            continue
        rows.append(c)
        (in_j if c[5] == "in" else out_j).add(c[6])
    return in_j, out_j, rows


def drift_text(cur_in, cur_out, base_in, base_out):
    """对表基准的漂移文本（与 05 --ref 的 stdout 同格式，便于与认证日志互核）。"""
    parts = []
    for label, cur, base in (("盒内新增", cur_in, base_in), ("盒内消失", base_in, cur_in),
                             ("盒外新增", cur_out, base_out), ("盒外消失", base_out, cur_out)):
        diff = cur - base
        if diff:
            parts.append("%s：%s" % (label, sorted(diff)))
    return " ".join(parts) + " " if parts else "same"


def collect(stage, base_sets):
    """一台阶 -> 台账行（17 列，顺序同 LEDGER_HEADER）。"""
    if stage in ABORTED:
        cut, aR, bR, status = ABORTED[stage]
        return [stage, cut, aR, bR] + ["-"] * 11 + ["-", status]
    work = os.path.join(TMP, "box_work_" + STAGE_WORK.get(stage, stage))
    stage_dir = os.path.join(TMP, "01_numeric_" + stage)
    rep = read_report(work)
    summ = read_summary(stage_dir)
    cur_in, cur_out, _ = apparent_sets(work)
    return [stage, summ["seedCut"], summ["aRange"], summ["bRange"],
            *(rep.get(k, "?") for k in REPORT_KEYS[:7]),
            summ["integralCount"], summ["equationCount"], summ["exportWall"],
            rep.get("rrWallSeconds", "?"),
            drift_text(cur_in, cur_out, *base_sets), rep.get("status", "?")]


def write_ledger():
    base_in, base_out, _ = apparent_sets(os.path.join(TMP, "box_work_" + BASELINE))
    rows = [collect(s, (base_in, base_out)) for s in STAGES]
    path = os.path.join(OUT_DIR, "envelope_ledger.tsv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(LEDGER_HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    bad = [r[0] for r in rows if len(r) != len(LEDGER_HEADER)]
    if bad:
        raise SystemExit("[ledger] 列数不符（%d 列）：%s" % (len(LEDGER_HEADER), bad))
    print("[ledger] 台账 %d 行 -> %s" % (len(rows), path))
    for r in rows:
        print("  %-9s %-9s %-8s 盒内 %-3s 盒外 %-2s 约化 %-4s 证零 %-4s 破坏 %-2s %s"
              % (r[0], r[2], r[3], r[5], r[6], r[8], r[9], r[10], r[16]))
    return rows


def write_masters():
    _, _, rows = apparent_sets(os.path.join(TMP, "box_work_" + M_STAGE))
    path = os.path.join(OUT_DIR, "masters_t3.tsv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("jkey\tflat\tbname\tsector\tparity\tsumpow\tinT3box\tstability\n")
        for c in rows:  # flat, bname, sector, parity, sumpow, inbox, jkey
            fh.write("\t".join([c[6], c[0], c[1], c[2], c[3], c[4], c[5],
                                STABILITY_NOTES.get(c[6], DEFAULT_STABILITY)]) + "\n")
    print("[ledger] 主积分清单 %d 行（%s）-> %s" % (len(rows), M_STAGE, path))
    unknown = [c[6] for c in rows if c[2] == "unknown"]
    if unknown:
        print("[ledger] 警告：%s 的 integral_map 有 %d 个 sector=unknown（04 的 "
              "sectorOfClass 缺 026 接触扇区规则，需重导出）" % (M_STAGE, len(unknown)))


def write_ex_saturation():
    path = os.path.join(OUT_DIR, "ex_saturation.tsv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("stage\tex\tsumBudget\ttargets\tmastersInBox\toutBoxCols\t"
                 "reduced\tzeros\tbroken\tsystemMasters\tstatus\n")
        for ex in EX_LADDER:
            rep = read_report(os.path.join(TMP, "box_work_%s_ex%d" % (EX_STAGE, ex)))
            if int(rep.get("ex", -1)) != ex:
                raise SystemExit("[ledger] box_work_%s_ex%d 的 ex 字段＝%s，与档名不符"
                                 % (EX_STAGE, ex, rep.get("ex")))
            fh.write("\t".join([EX_STAGE, str(ex), str(ex + 2),
                                *(rep.get(k, "?") for k in
                                  ["targets", "mastersInBox", "outBoxCols", "reduced",
                                   "zeros", "broken", "systemMasters", "status"])]) + "\n")
        print("[ledger] Ex 饱和阶梯 %d 档 -> %s" % (len(EX_LADDER), path))


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    write_ledger()
    write_masters()
    write_ex_saturation()
    return 0


if __name__ == "__main__":
    sys.exit(main())
