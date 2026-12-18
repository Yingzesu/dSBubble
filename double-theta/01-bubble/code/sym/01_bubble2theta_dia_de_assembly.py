#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""01_bubble2theta_dia_de_assembly.py —— E1==E2 对角（顶点折入）数值 DE 装配。

输入（dia_de/reduce_dia_pt1，st02+02n2+16a 产物；导出＝
01-bubble/test/singletheta_st_export_dia，ST1_VERTEX_CANON=1 折入系统：
Z3/Z4 顶点交换 a-升序＋对角 J^- 消灭，仅 ie1==ie2 成立）：
  rd_terms.tsv        02n2 产物：master(1..10)/var(1=ss11,2=E1,3=E2)/jkey/re/im
  co_numeric_q.tsv    16a 产物：target/slot/intval（F_Q，Q=2^63-25）
  master_members.tsv  st02 产物：master 1..10 成员（B 框架定义方程）
  extras.tsv          st02 可选产物：master 11.. = 幸存 B 单成员（首跑发现后补钉）
  ../singletheta_st_export_dia/integral_map.tsv        id/B/jkey
  ../singletheta_st_export_dia/dsibp-export-manifest.wl integralPhaseRules
                      id->0/1 与 equationRowPhases m->0/1

机制（同 16_，geew4 定案）：dB 框架求导行 dM_m/dv = Σ_t c_t·I^{p_t}·B_{id_t}
（c_t∈Q(i) 精确，p_t＝列相位），B_{id_t} 用 co_numeric_q 的 F_Q 表达代入，
系数按 Q(i)->F_Q[i] 投影。闭包判定＝B 槽残差全零。

对角专属检查（本脚本新增，超出 16_）：
  Euler   （门禁） 17/7·Om^ss11 + 3/5·Om^E1 + 3/5·Om^E2 == -16/13·Id
          （数值点 pt-dia = dsc3=17/7, ie1=ie2=3/5；scaling degree
          -2*eps*(1+delta) = -16/13 at eps=1/13, delta=7，st03 同式）
  VEQ     （报告） Om^E1 == Om^E2 全等（顶点对称预测：10 pin 全部
          τ1<->τ2 对称 + 折入把 swap 像并回同一代表 ⟹ 两矩阵恒等；
          接触行若不等，单列接触块 m1..3 计数供归因，不作退出码依据）

输出（同目录）：
  de_matrix.tsv       10 行 × N 列 F_p[i]（re im 成对；行 m/var）
  assembly_report.txt 逐行闭包判定、Euler 判定、VEQ 明细、规模摘要

用法：python -X utf8 01-bubble/code/sym/01_bubble2theta_dia_de_assembly.py [reduce_dir] [export_dir]
退出码：0 闭包＋Euler PASS；1 输入解析失败；2 B 残差行；3 Euler FAIL。"""

import os
import re
import sys
from fractions import Fraction

Q = 9223372036854775783          # 2^63-25，ratracer 计算域
PROJECT_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
VAR_NAMES = {1: "ss11", 2: "E1", 3: "E2"}
# 基维度/数值点可覆盖（7 基 de7 流程与 pt2 复核用；缺省＝10 pin 对角旧基）。
N_PIN = int(os.environ.get("SYM_PIN", "10"))
PT_SS11 = Fraction(os.environ.get("SYM_PT_SS11", "17/7"))
PT_E = Fraction(os.environ.get("SYM_PT_E", "3/5"))
EULER_TARGET = Fraction(-16, 13)  # -2*eps*(1+delta), eps=1/13, delta=7


def fp(x):
    return int(x) % Q


def finv(a):
    return pow(a % Q, Q - 2, Q)


def fq(fr):
    return fp(fr.numerator) * finv(fr.denominator) % Q


def cmul(a, b):
    return ((a[0] * b[0] - a[1] * b[1]) % Q, (a[0] * b[1] + a[1] * b[0]) % Q)


def cadd(a, b):
    return ((a[0] + b[0]) % Q, (a[1] + b[1]) % Q)


def cshow(a):
    return "%d,%d" % a


def parse_manifest_phases(path):
    text = open(path, encoding="utf-8").read()
    i0 = text.find('"integralPhaseRules"')
    if i0 < 0:
        return {}
    i1 = text.find('"equationRowPhases"', i0)
    seg = text[i0:i1 if i1 > 0 else i0 + 2000000]
    return {int(a): int(b) for a, b in re.findall(r"(\d+)\s*->\s*([01])", seg)}


def parse_manifest_rowphases(path):
    text = open(path, encoding="utf-8").read()
    i0 = text.find('"equationRowPhases"')
    if i0 < 0:
        return {}
    i1 = text.find('"constraintCount"', i0)
    seg = text[i0:i1 if i1 > 0 else i0 + 2000000]
    return {int(a): int(b) for a, b in re.findall(r"(\d+)\s*->\s*([01])", seg)}


def load_map(path):
    id2j, j2id = {}, {}
    for ln in open(path, encoding="utf-8"):
        s = ln.strip().strip('"')
        cols = s.split("\t")
        if len(cols) < 4 or not cols[0].isdigit():
            continue
        i = int(cols[0])
        jk = re.sub(r"\s+", "", cols[3])
        id2j[i] = jk
        j2id[jk] = i
    return id2j, j2id


def load_co(path):
    co = {}
    for ln in open(path, encoding="utf-8"):
        s = ln.strip().strip('"')
        cols = s.split("\t")
        if len(cols) < 3 or not cols[0].startswith(("B[", "CO")):
            continue
        tgt, slot, val = cols[0], cols[1], int(cols[2])
        kind = "master" if slot.isdigit() else "B"
        co.setdefault(tgt, []).append((kind, slot, val))
    return co


def main():
    red = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        PROJECT_ROOT, "bubble", "tmp_results", "dia_de", "reduce_dia_pt1")
    exp = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        PROJECT_ROOT, "bubble", "test", "singletheta_st_export_dia")

    id2j, j2id = load_map(os.path.join(exp, "integral_map.tsv"))
    phases = parse_manifest_phases(os.path.join(exp, "dsibp-export-manifest.wl"))
    rowph = parse_manifest_rowphases(os.path.join(exp, "dsibp-export-manifest.wl"))
    missing_rp = [m for m in range(1, N_PIN + 1) if m not in rowph]
    if missing_rp:
        print("[01] FAIL equationRowPhases missing rows %s" % missing_rp[:5])
        sys.exit(1)

    extras = {}
    extras_path = os.path.join(red, "extras.tsv")
    if os.path.exists(extras_path):
        for ln in open(extras_path, encoding="utf-8"):
            s = ln.strip().strip('"')
            cols = s.split("\t")
            if len(cols) >= 3 and cols[0].isdigit():
                extras[int(cols[0])] = cols[1]
    n_master = max(extras) if extras else N_PIN

    co_path = os.path.join(red, "co_numeric_q.tsv")
    if not os.path.exists(co_path):
        print("[01] FAIL co_numeric_q.tsv missing (run 16a first)")
        sys.exit(1)
    co = load_co(co_path)

    rd_path = os.path.join(red, "rd_terms.tsv")
    if not os.path.exists(rd_path):
        print("[01] FAIL rd_terms.tsv missing (run 02n2 first)")
        sys.exit(1)
    rows = []
    for ln in open(rd_path, encoding="utf-8"):
        s = ln.strip().strip('"')
        cols = s.split("\t")
        if len(cols) < 5 or not cols[0].isdigit():
            continue
        rows.append((int(cols[0]), int(cols[1]), cols[2],
                     Fraction(cols[3]), Fraction(cols[4])))
    print("[01] rd_terms %d 项；co targets %d；phases %d；masters %d（extras %d）"
          % (len(rows), len(co), len(phases), n_master, len(extras)))

    de = {}
    report = []
    n_bad = 0
    for m in range(1, N_PIN + 1):
        for v in range(1, 4):
            vec = {j: (0, 0) for j in range(1, n_master + 1)}
            resid = {}
            terms = [r for r in rows if r[0] == m and r[1] == v]
            miss = []
            zero_int = []
            for _m, _v, jk, cre, cim in terms:
                jid = j2id.get(jk)
                if jid is None:
                    miss.append(jk)
                    continue
                d1 = (jid - 1) % 99 + 1
                r0 = (jid - 1) // 99
                d2 = r0 % 99 + 1
                d3 = r0 // 99 + 1
                bname = "B[%d,%d,%d]" % (d1, d2, d3)
                ph = phases.get(jid, 0)
                coef = (fp(cre.numerator) * finv(cre.denominator) % Q,
                        fp(cim.numerator) * finv(cim.denominator) % Q)
                if ph:
                    coef = ((-coef[1]) % Q, coef[0])
                cells = co.get(bname)
                if cells is None:
                    # CO 无条目＝该积分在此点被系统约化为零（02n3 zeroIntegral 先例）
                    zero_int.append(bname)
                    continue
                for kind, slot, val in cells:
                    mult = cmul(coef, (val % Q, 0))
                    if kind == "master":
                        vec[int(slot)] = cadd(vec[int(slot)], mult)
                    else:
                        resid[slot] = cadd(resid.get(slot, (0, 0)), mult)
            nz_resid = {k: v for k, v in resid.items() if k and (v[0] or v[1])}
            # 行规范：rowPh[m]=1 时该行整体乘 I^-rowPhase = -i
            if rowph.get(m, 0) == 1:
                vec = {j: (vec[j][1], (-vec[j][0]) % Q) for j in vec}
            ok = (not nz_resid) and (not miss)
            if not ok:
                n_bad += 1
            de[(m, v)] = vec
            report.append(
                "m%d_%s\tterms=%d\tclosure=%s\tresidB=%d%s\textraCols=%s%s"
                % (m, VAR_NAMES[v], len(terms), "OK" if ok else "BAD",
                   len(nz_resid), ("\tmissing=%s" % miss[:3]) if miss else "",
                   ",".join(str(j) for j in sorted(
                       {j for j in extras if vec[j] != (0, 0)})) or "-",
                   ("\tzeroInt=%s" % ",".join(zero_int)) if zero_int else ""))

    # ---- Euler 门禁（数值点 pt-dia，F_Q 同余） ----
    c_ss = fq(PT_SS11)
    c_e = fq(PT_E)
    c_tgt = fq(EULER_TARGET)
    euler_bad = []
    for m in range(1, N_PIN + 1):
        acc = {j: (0, 0) for j in range(1, n_master + 1)}
        for v, cv in ((1, c_ss), (2, c_e), (3, c_e)):
            acc = {j: cadd(acc[j], cmul((cv, 0), de[(m, v)][j])) for j in acc}
        for j in range(1, n_master + 1):
            want = (c_tgt % Q, 0) if j == m else (0, 0)
            if acc[j] != want:
                euler_bad.append((m, j))
    euler_ok = not euler_bad

    # ---- VEQ：Om^E1 == Om^E2（顶点对称预测，报告不作门禁） ----
    veq_bad = []
    veq_bad_contact = 0
    for m in range(1, N_PIN + 1):
        for j in range(1, n_master + 1):
            if de[(m, 2)][j] != de[(m, 3)][j]:
                veq_bad.append((m, j))
                if m <= 3:
                    veq_bad_contact += 1
    veq_ok = not veq_bad

    with open(os.path.join(red, "de_matrix.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("row\t" + "\t".join("m%d" % j for j in range(1, n_master + 1)) + "\n")
        for m in range(1, N_PIN + 1):
            for v in range(1, 4):
                fh.write("u%d_%s\t" % (m, VAR_NAMES[v]) +
                         "\t".join(cshow(de[(m, v)][j]) for j in range(1, n_master + 1)) + "\n")

    with open(os.path.join(red, "assembly_report.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("rdTerms\t%d\nmasters\t%d\ncoTargets\t%d\nphases\t%d\nbadRows\t%d\n"
                 % (len(rows), n_master, len(co), len(phases), n_bad))
        fh.write("euler\t%s\teulerBadCells\t%d\n" % ("PASS" if euler_ok else "FAIL", len(euler_bad)))
        fh.write("veqE1E2\t%s\tveqBadCells\t%d\tcontactRows\t%d\n"
                 % ("IDENTICAL" if veq_ok else "DIFFER", len(veq_bad), veq_bad_contact))
        fh.write("\n".join(report) + "\n")
        if extras:
            fh.write("extrasMap\t" + "\t".join("%d=%s" % (k, v) for k, v in sorted(extras.items())) + "\n")
    print("[01] 装配完成：badRows %d；Euler %s（bad %d）；VEQ %s（bad %d，contact %d）"
          % (n_bad, "PASS" if euler_ok else "FAIL", len(euler_bad),
             "IDENTICAL" if veq_ok else "DIFFER", len(veq_bad), veq_bad_contact))
    if n_bad:
        return 2
    if not euler_ok:
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
