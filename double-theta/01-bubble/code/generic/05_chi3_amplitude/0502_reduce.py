# -*- coding: utf-8 -*-
"""0502_reduce.py —— χ³ 族成员→双θ 17 主积分解析约化（check 步骤 2 收口）。

用途：把 check 管线步骤 2 导出的 formal IBP 系统（02_export 的 probe_mlchi3.eqns，
轨迹代换 β=0、α_i=δ·ε、dim=3−2ε、ss11→dsc3 后 4 自由变量 ip1/ip2/dsc3/ep）连同
17 条 U 定义（02_defn 的 defn.eqns，U[i]＝旧存档 u_map 成员线性组合，已对表
验证）一起交给 WSL ratracer 做解析重构（无 set＝全部变量留符号，FireFly 有理函数），
把 χ³ 振幅 A_{++} 展开所需的 108 个族成员（步骤 1 pp_expansion.tsv 的 54 个
(a1,a2,b1,b2) 组合 × {p,m} 商）约化到 17 主积分基，产出 CO 表供后续装配
（步骤 4：S_χ³ 边界代换＋R̂(δ=7) 输运）与论文对表。

管线位置：01-bubble/test/check_04_cde_paper_mlchi3（massless χ³ 振幅 check）步骤 2。
输入：CHI3_AMPRT/02_export_<tag>/{integral_map.tsv, defn.eqns, probe_mlchi3.eqns}；
      CHI3_AMPRT/pp_expansion.tsv（步骤 1 ++ 展开成员组合清单）；
      reduction/bubble/generic/symmetric_zeros.tsv（lsym 认证对称零点：无 CO 行的
      target 若属零点表则按零约化落盘，不算闭包破坏）。
输出：CHI3_AMPRT/02_reduce_<tag>/{keep.txt, ratracer_run.log, co_mlchi3.tsv,
      reduce_report.txt}；WSL job（WSL_ROOT/mlchi02_<tag>）用后即清（先列体积）。
环境变量：B2T_MLCHI3_TAG（导出标签，缺省 mlchi3）；
      B2T_MLCHI3_ALLOW_PARTIAL（＝1 允许部分 target 不在本导出包络（模式测试用）；
      缺省 0：108 个 target 缺一即硬失败）；
      B2T_RATRACER_THREADS／B2T_RATRACER_TIMEOUT（同 0210 约定，16／14400）。
退出码：0 成功；1 输入缺失；2 约化失败／闭包破坏／target 缺失／WSL 资源让行。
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
from b2t_de_matrix import THREADS, TIMEOUT, WSL_ROOT, to_mount, wsl  # noqa: E402

# ratracer reconstruct 输出的 CO 行格式（0400 同款）：CO[target, col] = expr;
CO_RE = re.compile(r"CO\[([A-Za-z_][A-Za-z_0-9]*(?:@\d+|\[[\d,]+\])),"
                   r"\s*([A-Za-z_][A-Za-z_0-9]*(?:@\d+|\[[\d,]+\]))\]\s*=\s*\n?\s*([^;]+);")
# U 族列名：U[i] 或 U@i（defn.eqns 定义 17 条）
UCOL_RE = re.compile(r"U(?:\[(\d+)\]|@(\d+))")
NORM = lambda s: re.sub(r"\s+", "", s)


def read_map(map_path):
    """integral_map.tsv -> (规范化 jkey -> (id, bname))。"""
    out = {}
    with open(map_path, encoding="utf-8") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 4 or c[0] == "id":
                continue
            out[NORM(c[3])] = (int(c[0]), c[1])
    return out


def read_targets(pp_path):
    """pp_expansion.tsv -> 54 个去重 (a1,a2,b1,b2) 组合（步骤 1 ++ 展开清单）。"""
    combos = set()
    with open(pp_path, encoding="utf-8") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) >= 8 and c[0] in ("0", "1"):
                combos.add((int(c[1]), int(c[2]), int(c[3]), int(c[4])))
    if not combos:
        raise RuntimeError("%s 无有效组合行" % pp_path)
    return sorted(combos)


def jkey_of(a1, a2, b1, b2, kind):
    """组合 -> 族成员 linesym 规范 J 键：b 升序（lo 槽带类位 c=n1，hi 槽置 0），a 不动。

    integral_map 只存线交换规范代表元（01-bubble/code/bubble2theta_line_sym.wl，
    对称零点下 σ=+1 无符号无相位；片条件 β1=β2=0、α1=α2 由 02_translate 代换
    保证），b1>b2 的原始成员形须查其 b 排序规范形，否则 18 个组合 36 个 target
    在 map 中缺席。"""
    n1 = 1 if kind == "m" else 0
    lo, hi = sorted((b1, b2))
    return NORM("J[{%d,%d},{{%d,%d,0},{%d,0,0}},{}]" % (a1, a2, lo, n1, hi))


def read_zeros(path):
    """symmetric_zeros.tsv -> 规范化 jkey 集合（缺文件＝空集）。"""
    keys = set()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            for ln in fh:
                c = ln.rstrip("\n").split("\t")
                if len(c) >= 2 and c[0].strip():
                    keys.add(NORM(c[0]))
    return keys


def main() -> int:
    # GBK 控制台无法编码 ⊂ 等符号（曾致 print 崩溃、文件已全部落盘）；统一改 UTF-8。
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    tag = os.environ.get("B2T_MLCHI3_TAG", "mlchi3").strip() or "mlchi3"
    allow_partial = os.environ.get("B2T_MLCHI3_ALLOW_PARTIAL", "0").strip() == "1"
    chk = PATHS["CHI3_AMPRT"]
    exp_dir = os.path.join(chk, "02_export_" + tag)
    map_path = os.path.join(exp_dir, "integral_map.tsv")
    defn_path = os.path.join(exp_dir, "defn.eqns")
    probe_path = os.path.join(exp_dir, "probe_mlchi3.eqns")
    pp_path = os.path.join(chk, "pp_expansion.tsv")
    for p in (map_path, defn_path, probe_path, pp_path):
        if not os.path.exists(p):
            print("[mlchi-re] 失败：缺 %s（先跑 02_export／02_defn／01_expand）" % p)
            return 1

    # ---- U 定义规模（闭包列数）----
    defn_text = open(defn_path, encoding="utf-8").read()
    n_u = len(set(int(m) for m in re.findall(r"U\[(\d+)\]\*\(", defn_text)))
    if n_u != 17:
        print("[mlchi-re] 失败：defn.eqns U 块数 %d != 17" % n_u)
        return 1

    # ---- target 解析：108 个成员 -> B 名 ----
    jmap = read_map(map_path)
    combos = read_targets(pp_path)
    targets, missing = [], []
    for (a1, a2, b1, b2) in combos:
        for kind in ("p", "m"):
            jk = jkey_of(a1, a2, b1, b2, kind)
            if jk in jmap:
                targets.append((jk, jmap[jk][0], jmap[jk][1]))
            else:
                missing.append(jk)
    if missing and not allow_partial:
        print("[mlchi-re] 失败：%d 个 target 不在 integral_map（包络不足，首例 %s…）；"
              "扩 B2T_MLCHI3_BOX 或 ALLOW_PARTIAL=1 模式测试" % (len(missing), missing[:3]))
        return 2
    if missing:
        print("[mlchi-re] 模式测试：%d/%d target 不在本导出包络，跳过（首例 %s）"
              % (len(missing), len(missing) + len(targets), missing[0]))

    out_dir = os.path.join(chk, "02_reduce_" + tag)
    os.makedirs(out_dir, exist_ok=True)
    keep_path = os.path.join(out_dir, "keep.txt")
    with open(keep_path, "w", encoding="utf-8", newline="\n") as fh:
        for _jk, _tid, bname in targets:
            fh.write("CO[%s,*]\n" % bname)
    zeros = read_zeros(os.path.join(TASK_ROOT, "reduction", "bubble", "generic",
                                    "symmetric_zeros.tsv"))
    print("[mlchi-re] tag=%s U=%d target=%d（缺 %d）零点表 %d 条"
          % (tag, n_u, len(targets), len(missing), len(zeros)))

    # ---- WSL 资源让行（与他任务 ratracer 串行）----
    n_run = int((wsl("pgrep -c ratracer").stdout.strip() or "0") or "0")
    mem_gib = 0
    mem_ln = wsl("sed -n 's/^MemAvailable:  *//p' /proc/meminfo").stdout
    if mem_ln.split():
        mem_gib = int(mem_ln.split()[0]) // 1048576
    if n_run >= 4 or mem_gib < 24:
        print("[mlchi-re] WSL 资源不足让行（ratracer×%d、MemAvailable %dGiB）" % (n_run, mem_gib))
        return 2

    # ---- ratracer：U 族先定义（最后消元＝优先存活），无 set（4 变量全留符号）----
    job = "mlchi02_%s" % re.sub(r"[^A-Za-z0-9_.-]+", "_", tag)
    out_win = os.path.join(out_dir, "reconstruct_out.txt")
    if os.path.exists(out_win):
        os.remove(out_win)
    wsl("rm -rf %s/%s; mkdir -p %s/%s" % (WSL_ROOT, job, WSL_ROOT, job))
    cmd = ("cd %s/%s && ratracer "
           "define-family U --indices=1 "
           "load-equations %s load-equations %s "
           "solve-equations "
           "choose-equation-outputs --family=B --maxr=999 --maxs=999 --maxd=999 "
           "keep-outputs %s optimize finalize "
           "reconstruct --threads=%d --to=%s"
           % (WSL_ROOT, job, to_mount(defn_path), to_mount(probe_path),
              to_mount(keep_path), THREADS, to_mount(out_win)))
    print("[mlchi-re] ratracer 解析重构运行中（%d 线程，timeout %ds，4 自由变量）..."
          % (THREADS, TIMEOUT))
    t0 = time.monotonic()
    proc = wsl(cmd, timeout=TIMEOUT)
    elapsed = time.monotonic() - t0
    with open(os.path.join(out_dir, "ratracer_run.log"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("wallSeconds\t%.1f\nreturncode\t%d\nthreads\t%d\ntag\t%s\n"
                 "targets\t%d\n\n== stdout ==\n%s\n== stderr ==\n%s"
                 % (elapsed, proc.returncode, THREADS, tag, len(targets),
                    (proc.stdout or "")[-20000:], (proc.stderr or "")[-20000:]))
    if proc.returncode != 0 or not os.path.exists(out_win):
        print("[mlchi-re] 失败：ratracer rc=%d，见 %s"
              % (proc.returncode, os.path.join(out_dir, "ratracer_run.log")))
        return 2
    print("[mlchi-re] ratracer 用时 %.0f s" % elapsed)

    # ---- CO 解析与闭包核对 ----
    text = open(out_win, encoding="utf-8").read()
    tid_of = {bname: tid for _jk, tid, bname in targets}
    want = {bname: jk for jk, _tid, bname in targets}
    rows, nonmaster, got = [], set(), set()
    for m in CO_RE.finditer(text):
        tgt, col, expr = m.group(1), m.group(2), m.group(3).strip()
        if tgt not in want:
            continue
        got.add(tgt)
        cm = UCOL_RE.fullmatch(col)
        if not cm or not (1 <= int(cm.group(1) or cm.group(2)) <= n_u):
            nonmaster.add(col)
            continue
        rows.append((tgt, int(cm.group(1) or cm.group(2)), expr.replace("\n", " ")))
    if nonmaster:
        print("[mlchi-re] 闭包破坏：%d 个 CO 列不在 U[1..%d] 基内（列 %s…）——包络或 U 定义不足"
              % (len(nonmaster), n_u, sorted(nonmaster)[:6]))
        return 2
    missing_co = sorted(set(want) - got)
    zero_miss = [b for b in missing_co if want[b] in zeros]
    hard_miss = [b for b in missing_co if b not in zero_miss]
    if hard_miss:
        print("[mlchi-re] 失败：%d 个 target 无 CO 行且非对称零点（%s…）"
              % (len(hard_miss), hard_miss[:6]))
        return 2
    for b in zero_miss:
        rows.append((b, 0, "0"))
    if zero_miss:
        print("[mlchi-re] %d 个 target 为对称零点，按零约化行落盘" % len(zero_miss))

    tsv = os.path.join(out_dir, "co_mlchi3.tsv")
    with open(tsv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("target\ttargetId\tmasterIdx\texpr\n")
        for tgt, mi, expr in rows:
            fh.write("%s\t%d\t%d\t%s\n" % (tgt, tid_of[tgt], mi, expr))
    free_vars = sorted({v for _t, _m, e in rows
                        for v in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", e)
                        if v in ("ip1", "ip2", "dsc3", "ep")})
    report = [
        "tag: %s   U 定义: %d 条（defn.eqns）" % (tag, n_u),
        "target: %d 个（p/m 商；缺包络跳过 %d 个）；CO 行 %d；对称零点 %d 个"
        % (len(targets), len(missing), len(rows), len(zero_miss)),
        "闭包: 全部列 ⊂ U[1..%d]（无非主积分列）" % n_u,
        "自由变量: ip1, ip2, dsc3, ep（无 set，完全解析）；表达式内出现: %s"
        % (", ".join(free_vars) or "无"),
        "ratracer 用时: %.0f s（reconstruct，%d 线程）" % (elapsed, THREADS),
        "产物: co_mlchi3.tsv（体积 %.2f MiB）"
        % (os.path.getsize(tsv) / 1048576),
    ]
    with open(os.path.join(out_dir, "reduce_report.txt"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("\n".join(report) + "\n")
    print("\n".join(report))

    size = wsl("du -sh %s/%s" % (WSL_ROOT, job)).stdout.strip()
    print("[mlchi-re] 清理 WSL job：%s" % size)
    wsl("rm -rf %s/%s" % (WSL_ROOT, job))
    return 0


if __name__ == "__main__":
    sys.exit(main())
