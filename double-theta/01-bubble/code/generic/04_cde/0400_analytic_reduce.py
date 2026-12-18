# -*- coding: utf-8 -*-
"""0400_analytic_reduce.py —— 步骤 4.2 的单变量解析约化（gen／sym 两线共用）。

用途：把一个 stage 的 formal IBP 系统用 ratracer 的 `reconstruct`（FireFly 有理
函数重构）解析约化到强制主积分基，**留下一个 backend 变量作符号**（其余按 stage
的数值点 `set`），得到 CO[target, master] 的运动学解析表达式。产物交
0410_de_symbolic.wl 装配符号 DE（管线步骤 4.2：先单变量解析约化、确认该变量的
dlog DE，再 4.4 完全解析）。

与数值 DE（0210 → 01-bubble/code/b2t_de_matrix.py）的差别只有两处：
  1. keep 的 target 是**求导像积分本身**（de_targets.tsv 的 B 名列，即 ds 展开的
     后代 J），不是 DV 符号——解析路线不用 DV 机制，求导与代入在 0410 的 Wolfram
     端做（ds[J,var] 的系数保持 ss11/P1/P2 符号，故乘积法则自动正确）；
  2. 末命令是 `reconstruct`（有自由变量）而不是 `reconstruct0`（全 set）。
输入文件（probe.eqns／master.eqns）复用 stage 的 work 目录，与数值 DE 逐字同源，
故缺文件时先跑该线的数值 DE 入口。

环境变量：
  B2T_DE_STAGE   stage 名（缺省按线：gen 02_de_de、sym 07_de_de）
  B2T_ANA_FREE   留作符号的 backend 变量，逗号分隔（缺省 dsc3）；取 all（或空）＝
                 三个变量全留符号，即管线步骤 4.4 的完全解析约化。其余变量按 stage
                 的 ratracer_set.txt 数值点 set（set 必须位于 load-equations 之前）
  B2T_ANA_SET    覆盖数值点，形如 "ip1=23/9,ip2=29/11"（未列出的仍按 stage 点）
  B2T_ANA_OUT    输出目录（缺省 01-bubble/tmp_results/analytic_<line>_<stage>_<free>，
                 git 忽略；CO 表体积大，不入 reduction/）
  B2T_RATRACER_THREADS / B2T_RATRACER_TIMEOUT  同 0210
输出：co_table.tsv（target、targetId、masterIdx、expr）、phases.tsv、
reduce_report.txt、ratracer_run.log。
退出码：0 成功；1 输入缺失；2 约化失败或闭包破坏（有非主积分列）。
"""

import argparse
import os
import re
import sys
import time

sys.path.insert(0, os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..")))

from b2t_de_matrix import (PROJECT_ROOT, Run, THREADS, TIMEOUT, WSL_ROOT,  # noqa: E402
                           id_name, load_stage, to_mount, wsl)

CO_RE = re.compile(r"CO\[([A-Za-z_][A-Za-z_0-9]*(?:@\d+|\[[\d,]+\])),"
                   r"\s*([A-Za-z_][A-Za-z_0-9]*(?:@\d+|\[[\d,]+\]))\]\s*=\s*\n?\s*([^;]+);")


def read_targets(stage_dir):
    """de_targets.tsv -> [(B 名, J 键, isMaster)]（求导像清单，0200/07 落盘）。"""
    path = os.path.join(stage_dir, "de_targets.tsv")
    out = []
    for ln in open(path, encoding="utf-8"):
        ln = ln.strip()
        if ln.startswith('"') and ln.endswith('"'):
            ln = ln[1:-1].replace('\\"', '"')
        c = ln.split("\t")
        if len(c) >= 5:
            out.append((c[1], c[3], c[4]))
    if not out:
        raise RuntimeError("%s 无内容" % path)
    return out


def build_set_args(run, st, free_list, override):
    """set 参数串：free_list 内的变量留符号，其余取 stage 数值点（B2T_ANA_SET 覆盖）。

    free_list 覆盖全部 backend 变量时返回空串＝完全解析（不 set 任何变量，FireFly
    在全部变量上重构，管线步骤 4.4）。
    """
    pt = dict(st["point"])
    for kv in [s for s in override.split(",") if s.strip()]:
        k, v = kv.split("=")
        pt[k.strip()] = v.strip()
    unknown = [v for v in free_list if v not in run.cfg["point_vars"]]
    if unknown:
        raise RuntimeError("B2T_ANA_FREE=%s 不是本线 backend 变量 %s"
                           % (",".join(unknown), run.cfg["point_vars"]))
    return "".join("set %s %s " % (v, pt[v])
                   for v in run.cfg["point_vars"] if v not in free_list)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="gen", choices=["gen", "sym"])
    args = ap.parse_args()

    run = Run(args.line)
    st = load_stage(run)
    n = len(st["master_keys"])
    free_env = os.environ.get("B2T_ANA_FREE", "dsc3")
    free_list = list(run.cfg["point_vars"]) if free_env.strip().lower() in ("", "all") \
        else [v.strip() for v in free_env.split(",") if v.strip()]
    free_tag = "all" if set(free_list) == set(run.cfg["point_vars"]) else "_".join(free_list)
    if not free_list:
        print("[0400] 失败：B2T_ANA_FREE 解析为空（无自由变量＝数值约化，请走 0210）")
        return 1
    out_rel = os.environ.get("B2T_ANA_OUT", "")
    out_dir = out_rel if os.path.isabs(out_rel) else os.path.join(
        PROJECT_ROOT, out_rel or os.path.join("bubble", "tmp_results",
                                              "analytic_%s_%s_%s" % (args.line, run.stage, free_tag)))
    os.makedirs(out_dir, exist_ok=True)

    probe_eqns = os.path.join(run.work, "probe.eqns")
    master_eqns = os.path.join(run.work, "master.eqns")
    for p in (probe_eqns, master_eqns, os.path.join(run.stage_dir, "de_targets.tsv")):
        if not os.path.exists(p):
            print("[0400] 失败：缺 %s（先跑本线数值 DE 入口生成 RR 输入）" % p)
            return 1

    targets = read_targets(run.stage_dir)
    keep = os.path.join(out_dir, "keep.txt")
    with open(keep, "w", encoding="utf-8", newline="\n") as fh:
        for bname, _jk, _ism in targets:
            fh.write("CO[%s,*]\n" % bname)
    set_args = build_set_args(run, st, free_list, os.environ.get("B2T_ANA_SET", ""))
    # 相位表：0410 装配时把 CO 的 Kira 框架系数换回 J 框架
    # （J[id] == I^phase[id] Kira[id]），故 id -> phase 一并落盘。
    with open(os.path.join(out_dir, "phases.tsv"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("id\tbname\tphase\n")
        for i in sorted(st["phases"]):
            # 主积分（id 1..n）不在 integral_map，B 名按 base-99 重算即同名。
            fh.write("%d\t%s\t%d\n" % (i, id_name(i), st["phases"][i]))
    print("[0400] line=%s stage=%s 主积分 %d；解析约化 target %d 个；自由变量 %s；set=[%s]"
          % (args.line, run.stage, n, len(targets), free_tag, set_args.strip()))

    job = "ana0400_%s_%s_%s" % (args.line, re.sub(r"[^A-Za-z0-9_.-]+", "_", run.stage), free_tag)
    out_win = os.path.join(out_dir, "reconstruct_out.txt")
    if os.path.exists(out_win):
        os.remove(out_win)
    n_run = int((wsl("pgrep -c ratracer").stdout.strip() or "0"))
    mem_gib = int(wsl("sed -n 's/^MemAvailable:  *//p' /proc/meminfo").stdout.split()[0]) // 1048576
    if n_run >= 4 or mem_gib < 24:
        print("[0400] WSL 资源不足让行（ratracer×%d、MemAvailable %dGiB）" % (n_run, mem_gib))
        return 2
    cmd = ("cd %s/%s && ratracer %s"
           "define-family master --indices=1 "
           "load-equations %s load-equations %s "
           "solve-equations "
           "choose-equation-outputs --family=B --maxr=999 --maxs=999 --maxd=999 "
           "keep-outputs %s optimize finalize "
           "reconstruct --threads=%d --to=%s"
           % (WSL_ROOT, job, set_args, to_mount(master_eqns), to_mount(probe_eqns),
              to_mount(keep), THREADS, to_mount(out_win)))
    wsl("rm -rf %s/%s; mkdir -p %s/%s" % (WSL_ROOT, job, WSL_ROOT, job))
    print("[0400] ratracer 解析重构运行中（%d 线程，timeout %ds）..." % (THREADS, TIMEOUT))
    t0 = time.monotonic()
    proc = wsl(cmd, timeout=TIMEOUT)
    elapsed = time.monotonic() - t0
    with open(os.path.join(out_dir, "ratracer_run.log"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("wallSeconds\t%.1f\nreturncode\t%d\nthreads\t%d\nfree\t%s\nset\t%s\n"
                 "\n== stdout ==\n%s\n== stderr ==\n%s"
                 % (elapsed, proc.returncode, THREADS, free_tag, set_args.strip() or "（无）",
                    (proc.stdout or "")[-20000:], (proc.stderr or "")[-20000:]))
    if proc.returncode != 0 or not os.path.exists(out_win):
        print("[0400] 失败：ratracer rc=%d，见 %s" % (proc.returncode,
                                                      os.path.join(out_dir, "ratracer_run.log")))
        return 2
    print("[0400] ratracer 用时 %.0f s" % elapsed)

    # ---- CO 表解析与闭包核对 ----
    text = open(out_win, encoding="utf-8").read()
    bname_to_id = {v: k for k, v in st["id_to_bname"].items()}
    master_id = {id_name(i): i for i in range(1, n + 1)}
    MASTER_RE = re.compile(r"master(?:\[(\d+)\]|@(\d+))")

    def col_idx(col):
        """CO 列名 -> 主积分序号：强制基列写作 master[i]／master@i，也接受 B[..]。"""
        m = MASTER_RE.fullmatch(col)
        if m:
            return int(m.group(1) or m.group(2))
        return master_id.get(col)

    rows, nonmaster = [], set()
    got = set()
    for m in CO_RE.finditer(text):
        tgt, col, expr = m.group(1), m.group(2), m.group(3).strip()
        if tgt not in bname_to_id:
            continue
        got.add(tgt)
        mi = col_idx(col)
        if mi is None:
            nonmaster.add(col)
            continue
        rows.append((tgt, mi, expr.replace("\n", " ")))
    want = {b for b, _jk, _ism in targets}
    missing = sorted(want - got)
    if nonmaster:
        print("[0400] 闭包破坏：%d 个 CO 列不在 %d 主积分基内（列 %s…）——包络不足"
              % (len(nonmaster), n, sorted(nonmaster)[:6]))
        return 2
    # 对称幂次零点（lsym 认证恒零）无 CO 行：按零约化行落盘（expr=0、masterIdx=0
    # ——0410 的 masterRowOf 对 j=1..n 查键 0 恒缺席，自动得零向量）。
    zeros_path = os.path.join(PROJECT_ROOT, "reduction", "bubble",
                              "generic" if args.line == "gen" else "symbubble",
                              "symmetric_zeros.tsv")
    zero_keys = set()
    if os.path.exists(zeros_path):
        with open(zeros_path, encoding="utf-8") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            ci = h.index("jkey") if "jkey" in h else 0
            for ln in fh:
                c = ln.rstrip("\n").split("\t")
                if len(c) > ci and c[ci].strip():
                    zero_keys.add(re.sub(r"\s+", "", c[ci]))
    zero_missing = [b for b in missing
                    if re.sub(r"\s+", "", dict((b2, jk) for b2, jk, _s in targets)[b]) in zero_keys]
    hard_missing = [b for b in missing if b not in zero_missing]
    if hard_missing:
        print("[0400] 失败：%d 个 target 无 CO 行且非对称零点（%s…）"
              % (len(hard_missing), hard_missing[:6]))
        return 2
    for b in zero_missing:
        rows.append((b, 0, "0"))
    if zero_missing:
        print("[0400] %d 个 target 为对称零点，按零约化行落盘：%s"
              % (len(zero_missing), zero_missing))

    tsv = os.path.join(out_dir, "co_table.tsv")
    with open(tsv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("target\ttargetId\tmasterIdx\texpr\n")
        for tgt, mi, expr in rows:
            fh.write("%s\t%d\t%d\t%s\n" % (tgt, bname_to_id[tgt], mi, expr))
    free_vars = sorted({v for _t, _m, e in rows
                        for v in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", e)
                        if v in run.cfg["point_vars"]})
    report = [
        "line: %s   stage: %s   主积分: %d" % (args.line, run.stage, n),
        "自由变量: %s   set: %s" % (free_tag, set_args.strip() or "（无，完全解析）"),
        "解析约化 target: %d 个（全部约回主积分，无非主积分列）" % len(want),
        "CO 行数: %d   表达式内出现的 backend 变量: %s" % (len(rows), ", ".join(free_vars) or "无"),
        "ratracer 用时: %.0f s（reconstruct，%d 线程）" % (elapsed, THREADS),
        "产物: co_table.tsv（体积 %.1f MiB）；下一步 0410_de_symbolic.wl 装配符号 DE"
        % (os.path.getsize(tsv) / 1048576),
    ]
    with open(os.path.join(out_dir, "reduce_report.txt"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("\n".join(report) + "\n")
    print("\n".join(report))

    size = wsl("du -sh %s/%s" % (WSL_ROOT, job)).stdout.strip()
    print("[0400] 清理 WSL job：%s" % size)
    wsl("rm -rf %s/%s" % (WSL_ROOT, job))
    return 0


if __name__ == "__main__":
    sys.exit(main())
