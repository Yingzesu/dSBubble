#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0502_translate.py —— stage 02 之二：ibp.kira → probe_mlchi3.eqns。

任务（check_04_cde_paper_mlchi3 管线步骤 2 的翻译环节）：
  把 02_export 导出的 ε 符号化 ibp.kira（B 名 id*(coeff) 行、空行分块）翻译成
  ratracer 方程文件，并沿论文物理轨迹把调节子代换成 ε 符号：
    dim → 3-2ep、alpha1/alpha2 → delta*ep、beta1/beta2 → 0（delta 缺省 7，
    ep 留作自由变量）；ss11 的 backend 名改回 0421 约定的 dsc3（KB）。
  代换表从 manifest 的 coefficientVariableMap 读出（original→backend），不硬编码，
  避免包版本更动后 dsc 编号漂移。beta 代换（含 dsc3→0）先做、ss11 改名后做，
  顺次规避新旧 dsc3 撞名。
  翻译后自由变量集合固定为 {ip1, ip2, dsc3, ep}（0410/0421 的 backend 约定，
  下游 defn.eqns 同名）。P1/P2 的 -I 因子在导出端已并入系数（相位约定
  J[id] == I^phase[id]*B[id]）。

环境变量：
  B2T_MLCHI3_TAG    导出子目录后缀（须与 02_export 一致，缺省 mlchi3）
  B2T_MLCHI3_DELTA  物理轨迹 delta（缺省 7；alpha_i = delta*ep）
输出（导出目录 02_export_<tag>/ 内）：
  probe_mlchi3.eqns（B 名方程，直接喂 02_reduce 的 ratracer job）
  translate_report.txt（行数、块数、代换表、残留符号清单）
退出码：0 成功；1 输入缺失或 manifest 解析失败；2 行解析失败或代换后残留 dsc 轴。
"""
import os
import re
import sys

_TASK_ROOT = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import PATHS

LINE_RE = re.compile(r"(\d+)\*\((.*)\)")
MAP_RE = re.compile(r"<\|\s*\"?original\"?\s*->\s*([A-Za-z_][A-Za-z_0-9]*)\s*,\s*"
                    r"\"?backend\"?\s*->\s*\"([A-Za-z_][A-Za-z_0-9]*)\"\s*\|>")


def id_name(i):
    """B 名编码＝三个 1..99 指标（base-99，与 0001/0200 同款）。"""
    r = i - 1
    d1 = r % 99 + 1
    r //= 99
    d2 = r % 99 + 1
    r //= 99
    d3 = r + 1
    if d3 > 99:
        raise RuntimeError("积分 id %d 超出三指标 base-99 容量" % i)
    return "B[%d,%d,%d]" % (d1, d2, d3)


def main():
    tag = os.environ.get("B2T_MLCHI3_TAG", "mlchi3").strip() or "mlchi3"
    delta = os.environ.get("B2T_MLCHI3_DELTA", "7").strip() or "7"
    exp_dir = os.path.join(PATHS["CHI3_AMPRT"], "02_export_" + tag)
    kira = os.path.join(exp_dir, "userSystem", "ibp.kira")
    manifest = os.path.join(exp_dir, "dsibp-export-manifest.wl")
    for p in (kira, manifest):
        if not os.path.exists(p):
            print("[mlchi-tr] 失败：缺 %s（先跑 02_export）" % p)
            return 1

    mtext = open(manifest, encoding="utf-8").read()
    pairs = MAP_RE.findall(mtext)
    orig2back = {o: b for o, b in pairs}
    need = {"dim", "alpha1", "alpha2", "beta1", "beta2", "ss11"}
    if not need <= set(orig2back):
        print("[mlchi-tr] 失败：manifest coefficientVariableMap 缺 %s（实得 %s）"
              % (sorted(need - set(orig2back)), sorted(orig2back)))
        return 1
    print("[mlchi-tr] manifest 映射: %s" % sorted(orig2back.items()))

    # 代换次序：beta→0、alpha/dim→ε 轨迹，最后 ss11→dsc3（KB）改名。
    alpha_repl = "(%s*ep)" % delta
    ordered = [
        (orig2back["beta1"], "0"),
        (orig2back["beta2"], "0"),
        (orig2back["alpha1"], alpha_repl),
        (orig2back["alpha2"], alpha_repl),
        (orig2back["dim"], "(3 - 2*ep)"),
        (orig2back["ss11"], "dsc3"),
    ]

    out_lines, n_bad, n_lines = [], 0, 0
    for ln in open(kira, encoding="utf-8").read().split("\n"):
        s = ln.strip()
        if not s:
            out_lines.append("")
            continue
        m = LINE_RE.fullmatch(s)
        if m is None:
            n_bad += 1
            continue
        n_lines += 1
        coeff = m.group(2)
        for name, repl in ordered:
            coeff = re.sub(r"\b%s\b" % re.escape(name), repl, coeff)
        out_lines.append("%s*(%s)" % (id_name(int(m.group(1))), coeff))
    if n_bad:
        print("[mlchi-tr] 失败：ibp.kira 有 %d 行无法解析（格式变动？）" % n_bad)
        return 2

    text = "\n".join(out_lines)
    leftover = sorted(set(re.findall(r"\bdsc\d+\b", text)) - {"dsc3"})
    if leftover:
        print("[mlchi-tr] 失败：代换后残留 dsc 轴 %s（映射不全？）" % leftover)
        return 2
    idents = sorted({v for v in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text)
                     if v.startswith("dsc") or v in ("ip1", "ip2", "ep")})
    if set(idents) - {"ip1", "ip2", "dsc3", "ep"}:
        print("[mlchi-tr] 失败：意外自由符号 %s" % idents)
        return 2

    out = os.path.join(exp_dir, "probe_mlchi3.eqns")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text.rstrip("\n") + "\n")
    n_blocks = text.count("\n\n") + 1
    report = [
        "tag: %s   delta: %s" % (tag, delta),
        "ibp.kira 行: %d（方程行 %d，块 %d）" % (len(out_lines), n_lines, n_blocks),
        "代换表: %s" % "; ".join("%s->%s" % (n, r) for n, r in ordered),
        "代换后自由变量: %s" % ", ".join(idents),
        "产物: probe_mlchi3.eqns（%.1f MiB）" % (os.path.getsize(out) / 1048576),
    ]
    with open(os.path.join(exp_dir, "translate_report.txt"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(report) + "\n")
    print("\n".join(report))
    return 0


if __name__ == "__main__":
    sys.exit(main())
