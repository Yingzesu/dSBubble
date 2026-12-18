# -*- coding: utf-8 -*-
r"""0505_reduce.py —— χ³ check 步骤 5 之一：ε 符号化 DV→U 解析重构。

用途：把 check 管线的 ε 符号化 CDE 方程系统交给 WSL ratracer 做完全解析重构（无
set，4 自由变量 dsc3/ip1/ip2/ep 全留符号），得到 102 个 DV 求导符号在 17 条 U 基
上的展开 CO[DV[k], U[j]]，即 ε 符号化 DE 矩阵 Ξ(ep) 的数据源，供步骤 5 后续
（ε-form 验证＋R̂(δ=7) 提取＋输运）与论文对表使用。

系统＝02_export_<tag>/defn.eqns（17 条 U 定义，ε 符号 B 框架实系数）
    ＋02_export_<tag>/probe_mlchi3.eqns（χ³ 轨迹 formal IBP 主体，a[-4,3]×b[-4,9]
    包络沿用 stage-02 已跑通口径，β=0、α_i=7ε、dim=3−2ε、ss11→dsc3）
    ＋05_dv2eps_<tag>/dv2_eps.eqns（102 条 DV＝d(U^B)/dv_backend 实虚拆分，ε 符号）。
U 家族最先 define-family（最晚消元、优先存活），DV 次之；target 只取 DV（keep_eps.txt
102 行 CO[DV[..],*]）。

闭环断言（同 0422 口径）：CO 目标全为 DV[\d+,\d+]；列全在 U[1..17]；零块（dv2_map_eps
标记）不得有非零 CO 行；非零块必有 CO 行；reconstruct 变量必须含 ep（ε 符号化命脉，
缺即失败）。

管线位置：01-bubble/test/check_04_cde_paper_mlchi3（massless χ³ 振幅 check）步骤 5。
输入：CHI3_AMPRT/02_export_<tag>/{defn.eqns, probe_mlchi3.eqns}；
      CHI3_AMPRT/05_dv2eps_<tag>/{dv2_eps.eqns, keep_eps.txt, dv2_map_eps.tsv}。
输出：CHI3_AMPRT/05_reduce_<tag>/{reconstruct_out.txt, list_integrals.txt,
      ratracer_run.log, co2eps_table.tsv, reduce_report.txt}；
      WSL job（WSL_ROOT/mlchi05_<tag>）用后即清（先列体积）。
环境变量：B2T_MLCHI3_TAG（导出标签，缺省 mlchi3）；
      B2T_RATRACER_THREADS／B2T_RATRACER_TIMEOUT（b2t_de_matrix 约定，16／14400）。
退出码：0 成功；1 输入缺失；2 RR 失败／闭包破坏／ep 变量缺失／WSL 资源让行。
"""

import os
import re
import sys
import time

TASK_ROOT = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(TASK_ROOT, "common"))
sys.path.insert(0, os.path.join(TASK_ROOT, "01-bubble", "code"))

from paths import PATHS  # noqa: E402
from b2t_de_matrix import THREADS, TIMEOUT, WSL_ROOT, to_mount, wsl, CO_RE  # noqa: E402


def die(msg):
    print("[mlchi05-re] " + msg)
    raise SystemExit(2)


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    tag = os.environ.get("B2T_MLCHI3_TAG", "mlchi3").strip() or "mlchi3"
    chk = PATHS["CHI3_AMPRT"]
    exp_dir = os.path.join(chk, "02_export_" + tag)
    dv_dir = os.path.join(chk, "05_dv2eps_" + tag)
    out_dir = os.path.join(chk, "05_reduce_" + tag)
    defn_path = os.path.join(exp_dir, "defn.eqns")
    probe_path = os.path.join(exp_dir, "probe_mlchi3.eqns")
    dv2_path = os.path.join(dv_dir, "dv2_eps.eqns")
    keep_path = os.path.join(dv_dir, "keep_eps.txt")
    map_path = os.path.join(dv_dir, "dv2_map_eps.tsv")
    for p in (defn_path, probe_path, dv2_path, keep_path, map_path):
        if not os.path.exists(p):
            print("[mlchi05-re] 失败：缺 %s（先跑 02_export／02_defn／05_dv2eps）" % p)
            return 1

    # dv2_map_eps：k -> dvname,(uName,var,half,isZero)
    dvinfo = {}
    map_lines = open(map_path, encoding="utf-8").read().splitlines()[1:]
    for ln in map_lines:
        c = ln.split("\t")
        if len(c) == 6:
            dvinfo[c[1]] = (c[2], c[3], int(c[4]), c[5] == "True")
    if len(dvinfo) != 102:
        die("dv2_map_eps 行数 %d != 102" % len(dvinfo))

    os.makedirs(out_dir, exist_ok=True)
    out_win = os.path.join(out_dir, "reconstruct_out.txt")
    li_win = os.path.join(out_dir, "list_integrals.txt")
    if os.path.exists(out_win):
        os.remove(out_win)

    # ---- WSL 资源让行（与他任务 ratracer 串行）----
    n_run = int((wsl("pgrep -c ratracer").stdout.strip() or "0") or "0")
    mem_line = wsl("grep MemAvailable /proc/meminfo").stdout
    m_mem = re.search(r"MemAvailable:\s+(\d+)", mem_line)
    if m_mem is None:
        die("无法读取 WSL MemAvailable：%r" % mem_line[:80])
    mem_gib = int(m_mem.group(1)) // 1048576
    if n_run >= 4 or mem_gib < 24:
        die("WSL 资源不足让行（ratracer×%d、MemAvailable %dGiB）" % (n_run, mem_gib))

    # ---- ratracer：U 族先定义（最后消元＝优先存活），DV 族次之，无 set 全符号 ----
    job = "mlchi05_%s" % re.sub(r"[^A-Za-z0-9_.-]+", "_", tag)
    cmd = ("cd %s/%s && ratracer "
           "define-family U --indices=1 define-family DV --indices=2 "
           "load-equations %s load-equations %s load-equations %s "
           "solve-equations "
           "choose-equation-outputs --family=DV --maxr=999 --maxs=999 --maxd=999 "
           "keep-outputs %s optimize finalize "
           "list-integrals --to=%s reconstruct --threads=%d --to=%s"
           % (WSL_ROOT, job, to_mount(defn_path), to_mount(probe_path),
              to_mount(dv2_path), to_mount(keep_path), to_mount(li_win),
              THREADS, to_mount(out_win)))
    wsl("rm -rf %s/%s; mkdir -p %s/%s" % (WSL_ROOT, job, WSL_ROOT, job))
    print("[mlchi05-re] ratracer 解析重构运行中（%d 线程，timeout %ds，4 自由变量含 ep）..."
          % (THREADS, TIMEOUT))
    t0 = time.monotonic()
    proc = wsl(cmd, timeout=TIMEOUT)
    elapsed = time.monotonic() - t0
    with open(os.path.join(out_dir, "ratracer_run.log"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("wallSeconds\t%.1f\nreturncode\t%d\nthreads\t%d\ntag\t%s\n\n"
                 "== stdout ==\n%s\n== stderr ==\n%s"
                 % (elapsed, proc.returncode, THREADS, tag,
                    (proc.stdout or "")[-20000:], (proc.stderr or "")[-20000:]))
    if proc.returncode != 0 or not os.path.exists(out_win):
        die("ratracer rc=%d，见 %s" % (proc.returncode,
            os.path.join(out_dir, "ratracer_run.log")))
    print("[mlchi05-re] ratracer 用时 %.0f s" % elapsed)

    # ---- ep 变量在场核验（ε 符号化命脉；先剥 ANSI 色码，头行后逐行取 “- 名”）----
    rr_log = open(os.path.join(out_dir, "ratracer_run.log"), encoding="utf-8").read()
    rr_log = re.sub(r"\x1b\[[0-9;]*m", "", rr_log)
    rvars = []
    m_head = re.search(r"Reconstructing in (\d+) \(out of \d+\) variables:", rr_log)
    if m_head:
        n_var = int(m_head.group(1))
        for ln in rr_log[m_head.end():].split("\n")[:n_var + 2]:
            m_v = re.search(r"-\s*([A-Za-z_][A-Za-z_0-9]*)\s*$", ln.strip())
            if m_v:
                rvars.append(m_v.group(1))
    if "ep" not in rvars:
        die("reconstruct 变量缺 ep（实际 %s）——ε 符号化失败" % rvars)

    # ---- CO 解析与闭环断言（0422 同口径）----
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

    # 按 dv2_map_eps 的 k 序输出；零块只允许空/零 CO，非零块必须有 CO 行
    rows = []
    missing = []
    viol = []
    for ln in map_lines:
        c = ln.split("\t")
        if len(c) != 6:
            continue
        _k, dvname, u_name, var, half, zq = (c[0], c[1], c[2], c[3],
                                             int(c[4]), c[5] == "True")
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
        die("CO 中存在 dv2_map_eps 外的 DV 名：%s" % sorted(co)[:5])

    tsv = os.path.join(out_dir, "co2eps_table.tsv")
    with open(tsv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("uName\tvar\thalf\tj\tcoeff\n")
        for u_name, var, half, j, val in rows:
            fh.write("%s\t%s\t%d\t%d\t%s\n" % (u_name, var, half, j, val))

    n_dv = len(set((r[0], r[1]) for r in rows))
    n_zero = sum(1 for v in dvinfo.values() if v[3])
    n_ep_rows = sum(1 for r in rows if "ep" in r[4])
    report = [
        "tag: %s   系统：defn(17) + probe_mlchi3 + dv2_eps(102)（无 set，全符号）" % tag,
        "reconstruct 变量: %s（含 ep ✓）" % ", ".join(rvars),
        "闭环: CO 目标全 DV；列全在 U[1..17]；零块 %d 无非零行；非零块 CO 齐全" % n_zero,
        "co2eps_table.tsv: %d 行；覆盖 (u,var) %d/51；含 ep 的系数行 %d"
        % (len(rows), n_dv, n_ep_rows),
        "ratracer 用时: %.0f s（reconstruct，%d 线程）" % (elapsed, THREADS),
        "产物: co2eps_table.tsv（体积 %.2f MiB）" % (os.path.getsize(tsv) / 1048576),
    ]
    with open(os.path.join(out_dir, "reduce_report.txt"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("\n".join(report) + "\n")
    print("\n".join(report))

    du = wsl("du -sh %s/%s 2>/dev/null | head -1" % (WSL_ROOT, job)).stdout.strip()
    print("[mlchi05-re] 清理 WSL job %s/%s（体积 %s）" % (WSL_ROOT, job, du or "?"))
    wsl("rm -rf %s/%s" % (WSL_ROOT, job))
    return 0


if __name__ == "__main__":
    sys.exit(main())
